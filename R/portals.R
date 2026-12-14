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
#'   <https://genie.cbioportal.org/webAPI>) and store it in your operating
#'   system's credential store with the `keyring` package, using
#'   `"cBioPortalData"` as the service and the short portal name as the
#'   username:
#'
#'   ```
#'   keyring::key_set("cBioPortalData", "genie")
#'   ```
#'
#'   [cBioPortal()] then retrieves the token automatically. For instances not
#'   listed here, use the hostname as the username. The downloaded token file
#'   is plain text; delete it once the token is stored.
#'
#'   For non-interactive use (e.g., continuous integration), the token can
#'   instead be provided in the `CBIOPORTALDATA_TOKEN_<PORTAL>` environment
#'   variable, e.g., `CBIOPORTALDATA_TOKEN_GENIE`, which takes precedence over
#'   the keyring.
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
    hit <- match(tolower(hostname), portals[["portal"]])
    if (!is.na(hit))
        return(portals[["hostname"]][hit])
    ## a dot or a port (e.g., 'localhost:8080') marks a hostname; otherwise,
    ## the value is likely a mistyped short portal name
    is_host <- grepl("[.:]", hostname) ||
        identical(tolower(hostname), "localhost")
    if (!is_host)
        stop(
            "Unknown portal '", hostname, "'; use one of: ",
            paste(portals[["portal"]], collapse = ", "),
            " or a full hostname",
            call. = FALSE
        )
    row <- .portal_row(hostname)
    if (!is.null(row) && !identical(row[["hostname"]], hostname)) {
        message(
            "Using API host '", row[["hostname"]], "' for '", hostname, "'"
        )
        hostname <- row[["hostname"]]
    }
    hostname
}

.url_scheme <- function(x) {
    scheme <- regmatches(x, regexpr("^[A-Za-z][A-Za-z0-9+.-]*(?=://)", x,
        perl = TRUE))
    tolower(scheme)
}

.is_local_host <- function(hostname) {
    host <- tolower(hostname)
    if (startsWith(host, "["))
        ## IPv6 literal, optionally with a port, e.g., '[::1]:8080'
        host <- sub("^\\[([^]]*)\\].*$", "\\1", host)
    else if (!identical(host, "::1"))
        host <- sub(":[0-9]+$", "", host)
    host %in% c("localhost", "127.0.0.1", "::1")
}

.check_protocol <- function(protocol, hostname, token) {
    if (!identical(protocol, "http") || .is_local_host(hostname))
        return(invisible())
    if (length(token))
        stop(
            "Refusing to send a data access token to '", hostname,
            "' over http; it would not be encrypted. Use the default",
            " 'protocol = \"https\"'",
            call. = FALSE
        )
    warning(
        "Connecting to '", hostname, "' over http; the connection is not",
        " encrypted. Use the default 'protocol = \"https\"' when possible",
        call. = FALSE
    )
}

.KEYRING_SERVICE <- "cBioPortalData"

## keyring username: the short portal name for known instances, otherwise the
## hostname
.token_user <- function(hostname) {
    row <- .portal_row(hostname)
    if (is.null(row)) hostname else row[["portal"]]
}

.keyring_token <- function(username) {
    if (!requireNamespace("keyring", quietly = TRUE))
        return(character())
    tryCatch({
        keys <- keyring::key_list(service = .KEYRING_SERVICE)
        if (username %in% keys[["username"]])
            keyring::key_get(.KEYRING_SERVICE, username = username)
        else
            character()
    }, error = function(e) character())
}

.default_token <- function(hostname) {
    row <- .portal_row(hostname)
    if (!is.null(row)) {
        token <- Sys.getenv(
            paste0("CBIOPORTALDATA_TOKEN_", toupper(row[["portal"]]))
        )
        if (nzchar(token))
            return(token)
        ## avoid keyring access (and unlock prompts) for open instances
        if (!row[["token"]])
            return(character())
    }
    .keyring_token(.token_user(hostname))
}

.api_error <- function(err, hostname, protocol, token) {
    row <- .portal_row(hostname)
    if (inherits(err, c("http_401", "http_403"))) {
        what <- if (length(token)) "was not accepted" else "is required"
        website <- if (is.null(row)) hostname else row[["website"]]
        hint <- paste0(
            "\n  Download one at ", protocol, "://", website, "/webAPI",
            " and store it with:\n    keyring::key_set(\"",
            .KEYRING_SERVICE, "\", \"", .token_user(hostname), "\")"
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
