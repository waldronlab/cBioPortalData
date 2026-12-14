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
    expect_error(.resolve_hostname("nope"), "Unknown portal")
    expect_error(.resolve_hostname(c("msk", "jax")), "single string")
})

test_that(".default_token reads only the matching portal variable", {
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

test_that(".api_error gives informative messages", {
    err401 <- structure(
        class = c("http_401", "http_400", "http_error", "error", "condition"),
        list(message = "Unauthorized (HTTP 401).", call = NULL)
    )
    expect_error(
        .api_error(err401, "genie.cbioportal.org", "https", character()),
        "token is required.*genie.cbioportal.org/webAPI.*CBIOPORTALDATA_TOKEN_GENIE"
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
