local_envvar <- function(..., .env = parent.frame()) {
    new <- c(...)
    old <- Sys.getenv(names(new), unset = NA, names = TRUE)
    do.call(Sys.setenv, as.list(new))
    restore <- bquote({
        old <- .(old)
        unset <- is.na(old)
        if (any(unset)) Sys.unsetenv(names(old)[unset])
        if (any(!unset)) do.call(Sys.setenv, as.list(old[!unset]))
    })
    do.call(on.exit, list(restore, add = TRUE), envir = .env)
    invisible(old)
}

test_that("cBioPortalList lists known portals", {
    portals <- cBioPortalList()
    expect_s3_class(portals, "data.frame")
    expect_identical(
        portals[["portal"]], c("msk", "genie", "ccdi", "jax", "kidsfirst")
    )
    expect_false(anyDuplicated(portals[["hostname"]]) > 0L)
})

test_that(".resolve_hostname handles short names, URLs, and websites", {
    expect_identical(.resolve_hostname("msk"), "www.cbioportal.org")
    expect_identical(.resolve_hostname("GENIE"), "genie.cbioportal.org")
    expect_identical(
        .resolve_hostname("kidsfirst"), "pedcbioportal.kidsfirstdrc.org"
    )
    expect_identical(
        .resolve_hostname("https://www.cbioportal.org/study?id=acc_tcga"),
        "www.cbioportal.org"
    )
    expect_identical(
        .resolve_hostname("my.cbioportal.example.org"),
        "my.cbioportal.example.org"
    )
    expect_message(
        res <- .resolve_hostname("cbioportal.ccdi.cancer.gov"),
        "cbioportal-api.ccdi.cancer.gov"
    )
    expect_identical(res, "cbioportal-api.ccdi.cancer.gov")
    expect_identical(.resolve_hostname("localhost:8080"), "localhost:8080")
    expect_identical(.resolve_hostname("localhost"), "localhost")
    expect_identical(
        .resolve_hostname("http://localhost:8080/api"), "localhost:8080"
    )
    expect_identical(
        .resolve_hostname("my.example.org:8443"), "my.example.org:8443"
    )
    expect_error(.resolve_hostname("nope"), "Unknown portal")
    expect_error(.resolve_hostname(c("msk", "jax")), "single string")
})

test_that(".default_token reads only the matching portal variable", {
    local_mocked_bindings(.keyring_token = function(username) character())
    local_envvar(
        CBIOPORTALDATA_TOKEN_GENIE = "abc", CBIOPORTALDATA_TOKEN_KIDSFIRST = ""
    )
    expect_identical(.default_token("genie.cbioportal.org"), "abc")
    expect_identical(
        .default_token("pedcbioportal.kidsfirstdrc.org"), character()
    )
    expect_identical(.default_token("www.cbioportal.org"), character())
    expect_identical(.default_token("my.example.org"), character())
})

test_that(".default_token falls back to the keyring", {
    users <- character()
    local_mocked_bindings(.keyring_token = function(username) {
        users <<- c(users, username)
        paste0("key-", username)
    })
    local_envvar(
        CBIOPORTALDATA_TOKEN_GENIE = "env", CBIOPORTALDATA_TOKEN_KIDSFIRST = ""
    )
    ## environment variable takes precedence
    expect_identical(.default_token("genie.cbioportal.org"), "env")
    expect_identical(
        .default_token("pedcbioportal.kidsfirstdrc.org"), "key-kidsfirst"
    )
    expect_identical(.default_token("my.example.org"), "key-my.example.org")
    ## open instances never touch the keyring
    expect_identical(.default_token("www.cbioportal.org"), character())
    expect_identical(.default_token("cbioportal.informatics.jax.org"),
        character())
    expect_identical(users, c("kidsfirst", "my.example.org"))
})

test_that(".keyring_token returns stored keys and nothing otherwise", {
    skip_if_not_installed("keyring")
    local_mocked_bindings(
        key_list = function(service, ...) {
            expect_identical(service, "cBioPortalData")
            data.frame(service = service, username = "genie")
        },
        key_get = function(service, username, ...) "secret",
        .package = "keyring"
    )
    expect_identical(.keyring_token("genie"), "secret")
    expect_identical(.keyring_token("kidsfirst"), character())

    local_mocked_bindings(
        key_list = function(...) stop("no keyring backend"),
        .package = "keyring"
    )
    expect_identical(.keyring_token("genie"), character())
})

test_that(".api_error gives informative messages", {
    err401 <- structure(
        class = c("http_401", "http_400", "http_error", "error", "condition"),
        list(message = "Unauthorized (HTTP 401).", call = NULL)
    )
    expect_error(
        .api_error(err401, "genie.cbioportal.org", "https", character()),
        paste0(
            "token is required.*genie.cbioportal.org/webAPI.*",
            "key_set\\(\"cBioPortalData\", \"genie\"\\)"
        )
    )
    expect_error(
        .api_error(err401, "my.example.org", "https", character()),
        "my.example.org/webAPI.*key_set\\(\"cBioPortalData\", \"my.example.org\"\\)"
    )
    expect_error(
        .api_error(err401, "genie.cbioportal.org", "https", "x"),
        "was not accepted"
    )
    errhtml <- simpleError("lexical error: <!doctype html><html lang=\"en\">")
    expect_error(
        .api_error(errhtml, "example.org", "https", character()),
        "returned a web page"
    )
    other <- simpleError("something else")
    expect_error(
        .api_error(other, "example.org", "https", character()),
        "something else"
    )
})

test_that("cBioPortal connects to open portals by short name", {
    skip_if_offline()
    skip_on_bioc()

    for (portal in c("jax", "ccdi")) {
        api <- cBioPortal(portal)
        expect_s4_class(api, "cBioPortal")
        expect_identical(
            api@host,
            cBioPortalList()[["hostname"]][cBioPortalList()[["portal"]] == portal]
        )
        expect_gt(nrow(getStudies(api)), 0L)
    }
})

test_that("cBioPortal errors informatively without a token", {
    skip_if_offline()
    skip_on_bioc()
    local_envvar(CBIOPORTALDATA_TOKEN_GENIE = "")
    local_mocked_bindings(.keyring_token = function(username) character())

    expect_error(cBioPortal("genie"), "token is required")
})

test_that("empty molecular profiles and gene panels have columns", {
    skip_if_offline()
    skip_on_bioc()

    jax <- cBioPortal("jax")
    profs <- molecularProfiles(jax, "UCD")
    expect_identical(nrow(profs), 0L)
    expect_true(
        all(c("molecularProfileId", "molecularAlterationType") %in%
            names(profs))
    )
    expect_error(
        cBioPortalData(jax, studyId = "UCD", genes = "TP53",
            by = "hugoGeneSymbol"),
        "No molecular profiles"
    )

    ccdi <- cBioPortal("ccdi")
    expect_true("genePanelId" %in% names(genePanels(ccdi)))
})
