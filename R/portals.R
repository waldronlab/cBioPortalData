.PORTALS <- data.frame(
    portal = c("msk", "genie", "ccdi", "jax", "kidsfirst"),
    name = c(
        "cBioPortal for Cancer Genomics (MSK)",
        "AACR Project GENIE",
        "Childhood Cancer Data Initiative (CCDI) cBioPortal",
        "JAX Patient-Derived Xenograft (PDX) cBioPortal",
        "Kids First PedcBioPortal"
    ),
    hostname = c(
        "www.cbioportal.org",
        "genie.cbioportal.org",
        "cbioportal-api.ccdi.cancer.gov",
        "cbioportal.informatics.jax.org",
        "pedcbioportal.kidsfirstdrc.org"
    ),
    website = c(
        "www.cbioportal.org",
        "genie.cbioportal.org",
        "cbioportal.ccdi.cancer.gov",
        "cbioportal.informatics.jax.org",
        "pedcbioportal.kidsfirstdrc.org"
    ),
    token = c(FALSE, TRUE, FALSE, FALSE, TRUE),
    stringsAsFactors = FALSE
)

#' Known cBioPortal instances
#'
#' @description `cBioPortalList()` lists the cBioPortal instances known to the
#'   package. Use a value from the `portal` column as the `hostname` in
#'   [cBioPortal()], e.g., `cBioPortal("jax")`, to connect to that instance
#'   without typing its API hostname. Other instances can still be reached by
#'   giving their full hostname.
#'
#' @details Instances with `token = TRUE` require a data access token. Download
#'   one from the instance's web API page (e.g.,
#'   <https://genie.cbioportal.org/webAPI>) and either pass it (or the path to
#'   the downloaded file) as the `token` argument to [cBioPortal()] or set the
#'   `CBIOPORTALDATA_TOKEN_<PORTAL>` environment variable, e.g.,
#'   `CBIOPORTALDATA_TOKEN_GENIE`.
#'
#'   The `hostname` column gives the host serving the API, which may differ
#'   from the `website` users browse to (e.g., CCDI).
#'
#' @return A `data.frame` with columns `portal` (short name), `name`,
#'   `hostname` (API host), `website`, and `token` (whether a data access
#'   token is required)
#'
#' @seealso [cBioPortal()]
#'
#' @examples
#' cBioPortalList()
#'
#' @export
cBioPortalList <- function() {
    .PORTALS
}

.portal_row <- function(hostname) {
    portals <- cBioPortalList()
    hit <- match(hostname, portals[["hostname"]])
    if (is.na(hit))
        hit <- match(hostname, portals[["website"]])
    if (is.na(hit))
        NULL
    else
        portals[hit, , drop = FALSE]
}

.resolve_hostname <- function(hostname) {
    if (!isScalarCharacter(hostname))
        stop("'hostname' must be a single string; see 'cBioPortalList()'")
    hostname <- sub("^[A-Za-z]+://", "", hostname)
    hostname <- sub("/.*$", "", hostname)
    portals <- cBioPortalList()
    if (!grepl(".", hostname, fixed = TRUE)) {
        hit <- match(tolower(hostname), portals[["portal"]])
        if (is.na(hit))
            stop(
                "Unknown portal '", hostname, "'; use one of: ",
                paste(portals[["portal"]], collapse = ", "),
                " or a full hostname",
                call. = FALSE
            )
        return(portals[["hostname"]][hit])
    }
    row <- .portal_row(hostname)
    if (!is.null(row) && !identical(row[["hostname"]], hostname)) {
        message(
            "Using API host '", row[["hostname"]], "' for '", hostname, "'"
        )
        hostname <- row[["hostname"]]
    }
    hostname
}

.default_token <- function(hostname) {
    row <- .portal_row(hostname)
    if (is.null(row))
        return(character())
    token <- Sys.getenv(paste0("CBIOPORTALDATA_TOKEN_", toupper(row[["portal"]])))
    if (nzchar(token)) token else character()
}

.api_error <- function(err, hostname, protocol, token) {
    row <- .portal_row(hostname)
    if (inherits(err, c("http_401", "http_403"))) {
        what <- if (length(token)) "was not accepted" else "is required"
        hint <- if (!is.null(row))
            paste0(
                "\n  Download one at ", protocol, "://", row[["website"]],
                "/webAPI and pass it as 'token' or set ",
                "'CBIOPORTALDATA_TOKEN_", toupper(row[["portal"]]), "'"
            )
        stop(
            "A data access token ", what, " for '", hostname, "'", hint,
            call. = FALSE
        )
    }
    if (grepl("<!doctype html|<html", conditionMessage(err), ignore.case = TRUE))
        stop(
            "'", hostname, "' returned a web page, not the cBioPortal API;",
            " the API may be served from a different host.",
            " See 'cBioPortalList()' for known API hosts",
            call. = FALSE
        )
    stop(err)
}
