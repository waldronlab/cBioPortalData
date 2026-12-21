## Panel entries that mean the sample was not profiled with a targeted panel
.isTargetedPanel <- function(x) {
    !is.na(x) & !trimws(x) %in% c("", "NA", "-")
}

.gpmIdColumn <- function(gpm) {
    names(gpm)[toupper(names(gpm)) == "SAMPLE_ID"]
}

## Find the gene panel matrix column for a CNA assay: a column named as the
## assay ('cna' from data_cna.txt), one whose name ends the assay name (API
## profile IDs are '<studyId>_<stable_id>'), or else 'cna' / 'gistic'
.cnaPanelColumn <- function(gpm, assayName) {
    cols <- names(gpm)[toupper(names(gpm)) != "SAMPLE_ID"]
    lcols <- tolower(cols)
    lassay <- tolower(assayName)
    hit <- cols[lcols == lassay]
    if (!length(hit))
        hit <- cols[endsWith(lassay, paste0("_", lcols))]
    if (!length(hit))
        hit <- cols[lcols %in% c("cna", "gistic")]
    hit
}

## The targeted panel of each sample ID; NA when the sample has no targeted
## panel or is not in the gene panel matrix
.samplePanels <- function(gpm, panelCol, sampleIds) {
    idCol <- .gpmIdColumn(gpm)[1L]
    panels <- as.character(gpm[[panelCol]])[
        match(sampleIds, as.character(gpm[[idCol]]))
    ]
    panels[!.isTargetedPanel(panels)] <- NA_character_
    trimws(panels)
}

## Samples differ in gene coverage: more than one targeted panel, or a
## targeted panel alongside samples without one (e.g., whole exome)
.isMixedCoverage <- function(panels) {
    ids <- unique(panels[!is.na(panels)])
    length(ids) > 1L || (length(ids) == 1L && anyNA(panels))
}

.adviseCNAPanels <- function(mae) {
    gpm <- metadata(mae)[["gene_panel_matrix"]]
    cna <- names(mae)[tolower(names(mae)) == "cna"]
    if (is.null(gpm) || !length(.gpmIdColumn(gpm)) || length(cna) != 1L)
        return(invisible(FALSE))
    panelCol <- .cnaPanelColumn(gpm, cna)
    if (length(panelCol) != 1L)
        return(invisible(FALSE))
    panels <- .samplePanels(gpm, panelCol, colnames(mae[[cna]]))
    mixed <- !all(is.na(panels)) && .isMixedCoverage(panels)
    if (mixed)
        message(
            "'", cna, "' samples were profiled with different gene panels;",
            " genes not on a sample's panel may be coded as 0 (diploid).",
            "\n  See '?maskUnassayedCNA' to set them to NA."
        )
    invisible(mixed)
}

.fetchPanelGenes <- function(api, panelIds) {
    res <- lapply(stats::setNames(nm = panelIds), function(pid) {
        tryCatch(
            getGenePanel(api, genePanelId = pid),
            error = function(e) NULL
        )
    })
    Filter(NROW, res)
}

## Turn each panel definition (a character vector of gene symbols or a table
## with 'hugoGeneSymbol' and / or 'entrezGeneId' columns) into a list of
## upper case symbols and character Entrez IDs
.normalizePanelGenes <- function(panelGenes) {
    if (!is.list(panelGenes) || is.null(names(panelGenes)))
        stop("'panelGenes' must be a named list, one element per panel ID")
    lapply(panelGenes, function(pg) {
        if (is.character(pg) || is.factor(pg)) {
            symbols <- as.character(pg)
            entrez <- character(0L)
        } else {
            symbols <- as.character(pg[["hugoGeneSymbol"]])
            entrez <- as.character(pg[["entrezGeneId"]])
        }
        list(
            symbols = unique(toupper(trimws(stats::na.omit(symbols)))),
            entrez = unique(trimws(stats::na.omit(entrez)))
        )
    })
}

.assayGeneIds <- function(se) {
    rd <- rowData(se)
    symbols <- rownames(se)
    symCol <- intersect(c("Hugo_Symbol", "hugoGeneSymbol"), names(rd))
    if (length(symCol)) {
        rdsym <- as.character(rd[[symCol[1L]]])
        symbols <- ifelse(is.na(rdsym), symbols, rdsym)
    }
    entrez <- rep(NA_character_, nrow(se))
    entCol <- intersect(c("Entrez_Gene_Id", "entrezGeneId"), names(rd))
    if (length(entCol))
        entrez <- trimws(as.character(rd[[entCol[1L]]]))
    entrez[entrez %in% c("", "0", "NA")] <- NA_character_
    list(symbols = toupper(trimws(symbols)), entrez = entrez)
}

## A gene is on a panel when its Entrez ID or its symbol is listed
.onPanel <- function(geneIds, panel) {
    (!is.na(geneIds[["entrez"]]) &
        geneIds[["entrez"]] %in% panel[["entrez"]]) |
        geneIds[["symbols"]] %in% panel[["symbols"]]
}

## Mask the off-panel zeros of one panel's samples (columns `cols`)
.maskPanel <- function(mat, cols, offRows, aliasGuard) {
    skipped <- integer(0L)
    if (aliasGuard && length(offRows)) {
        sub <- mat[offRows, cols, drop = FALSE]
        called <- rowSums(!is.na(sub) & sub != 0) > 0
        skipped <- offRows[called]
        offRows <- offRows[!called]
    }
    sub <- mat[offRows, cols, drop = FALSE]
    zero <- !is.na(sub) & sub == 0
    sub[zero] <- NA
    mat[offRows, cols] <- sub
    list(matrix = mat, masked = sum(zero), skipped = skipped)
}

.checkMaskArgs <- function(mae, assayName, aliasGuard, verbose) {
    if (!is(mae, "MultiAssayExperiment"))
        stop("'mae' must be a 'MultiAssayExperiment'")
    if (!isSingleString(assayName) || !assayName %in% names(mae))
        stop(
            "'assayName' must be one of: ", paste(names(mae), collapse = ", ")
        )
    if (!isTRUEorFALSE(aliasGuard) || !isTRUEorFALSE(verbose))
        stop("'aliasGuard' and 'verbose' must be TRUE or FALSE")
    if (!is(mae[[assayName]], "SummarizedExperiment"))
        stop("'", assayName, "' must be a 'SummarizedExperiment'")
}

.maskMessage <- function(summ) {
    nkept <- nrow(summ[["skippedAliasGenes"]])
    kept <- if (nkept)
        sprintf("; 'aliasGuard' kept %d panel-gene pairs", nkept)
    message(
        "Set ", summ[["totalCellsMasked"]], " off-panel 0 calls in '",
        summ[["assayName"]], "' to NA across ",
        nrow(summ[["panelsProcessed"]]), " panels", kept
    )
}

.checkPanelCol <- function(gpm, assayName, panelCol) {
    idCol <- .gpmIdColumn(gpm)
    if (!length(idCol))
        stop("The 'gene_panel_matrix' has no 'SAMPLE_ID' column")
    if (is.null(panelCol)) {
        panelCol <- .cnaPanelColumn(gpm, assayName)
        if (length(panelCol) != 1L)
            stop(
                "Unable to identify the copy number column of the",
                " 'gene_panel_matrix'; set 'panelCol' to one of: ",
                paste(setdiff(names(gpm), idCol), collapse = ", ")
            )
    } else if (!isSingleString(panelCol) || !panelCol %in% names(gpm)) {
        stop("'panelCol' must be a column of the 'gene_panel_matrix'")
    }
    panelCol
}

## Gene lists of the panels found, from 'panelGenes' or else the API
.resolvePanelGenes <- function(api, panelGenes, panelIds) {
    if (is.null(panelGenes)) {
        if (is.null(api))
            api <- cBioPortal()
        panelGenes <- .fetchPanelGenes(api, panelIds)
    }
    panelGenes <- .normalizePanelGenes(panelGenes)
    unresolved <- setdiff(panelIds, names(panelGenes))
    if (length(unresolved))
        warning(
            "Gene lists not found for panels: ",
            paste(unresolved, collapse = ", "),
            "\n  Their samples are left unchanged", call. = FALSE
        )
    panelGenes[intersect(panelIds, names(panelGenes))]
}

## Mask each panel's samples. Only genes on at least one of the panels are
## masked; others are likely listed under another symbol.
.maskPanels <- function(mat, geneIds, panels, panelGenes, aliasGuard) {
    onPanels <- lapply(panelGenes, function(pg) .onPanel(geneIds, pg))
    onAnyPanel <- Reduce(`|`, onPanels, logical(nrow(mat)))
    stats <- skipped <- list()
    for (pid in names(panelGenes)) {
        cols <- which(panels %in% pid)
        offRows <- which(!onPanels[[pid]] & onAnyPanel)
        res <- .maskPanel(mat, cols, offRows, aliasGuard)
        mat <- res[["matrix"]]
        pg <- panelGenes[[pid]]
        stats[[pid]] <- DataFrame(
            genePanelId = pid,
            nSamples = length(cols),
            nPanelGenes = max(length(pg[["symbols"]]), length(pg[["entrez"]])),
            nGenesOffPanel = length(offRows),
            nCellsMasked = as.integer(res[["masked"]])
        )
        skipped[[pid]] <- DataFrame(
            genePanelId = rep(pid, length(res[["skipped"]])),
            gene = rownames(mat)[res[["skipped"]]]
        )
    }
    list(
        matrix = mat,
        onAnyPanel = onAnyPanel,
        panelsProcessed = .rbindOr(stats, DataFrame(
            genePanelId = character(0L), nSamples = integer(0L),
            nPanelGenes = integer(0L), nGenesOffPanel = integer(0L),
            nCellsMasked = integer(0L)
        )),
        skippedAliasGenes = .rbindOr(skipped, DataFrame(
            genePanelId = character(0L), gene = character(0L)
        ))
    )
}

.rbindOr <- function(dfs, empty) {
    if (length(dfs))
        do.call(rbind, unname(dfs))
    else
        empty
}

#' Set to NA the discrete copy number calls of genes a panel did not assay
#'
#' @description In studies sequenced on more than one targeted gene panel,
#'   the discrete copy number file (`data_cna.txt`) often holds `0` for genes
#'   that a sample's panel did not include. In the cBioPortal file format,
#'   `0` is a measured diploid call; for a gene the sample's panel did not
#'   target, the call should be missing (`NA`). Analyses that use those values
#'   count such samples as unaltered. `maskUnassayedCNA` uses the study's gene
#'   panel matrix to set those calls to `NA`.
#'
#' @details `cBioDataPack` stores the study's gene panel matrix
#'   (`data_gene_panel_matrix.txt`) in `metadata(mae)[["gene_panel_matrix"]]`,
#'   with one row per sample (`SAMPLE_ID`) and one column per molecular profile
#'   that gives each sample's gene panel ID. `loadStudy` and `cBioDataPack`
#'   show a message when the samples of the `cna` assay were profiled with
#'   different gene panels. They do not change the data.
#'
#'   For each targeted panel, `maskUnassayedCNA` sets to `NA` the `0` calls of
#'   genes not on that panel, in the samples profiled with it. Only genes that
#'   are on at least one panel of the study are masked: a gene on none of them
#'   is often listed under an older symbol than the panels use (e.g., `MLL2`
#'   for `KMT2D`), so it is left unchanged and reported in the summary.
#'   Non-zero calls are never changed. A gene is on a panel when its Entrez ID
#'   (from the `Entrez_Gene_Id` or `entrezGeneId` column of the assay's
#'   `rowData`) or its symbol is in the panel's gene list. Samples with no
#'   targeted panel (`NA`, `""`, `"NA"` or `"-"`, for example whole exome
#'   samples), samples absent from the gene panel matrix, and samples on
#'   panels whose gene lists could not be obtained are left unchanged. When
#'   all samples are on the same panel, nothing is changed.
#'
#'   With `aliasGuard = TRUE` (default), a gene that is not on a panel but has
#'   a non-zero call in any sample on that panel is left unchanged for that
#'   panel, since the call shows the gene was measured. This guards against
#'   genes listed in the panel under a different symbol (e.g., `WHSC1L1` and
#'   `NSD3`).
#'
#'   A summary is stored in `metadata(mae)[["cna_panel_mask_summary"]]`, a
#'   `list` with:
#'   * `assayName`, `panelCol`, `aliasGuard`: the settings used
#'   * `panelsProcessed`: a `DataFrame` with, for each panel, the number of
#'     samples, the number of genes in the panel's definition, the number of
#'     assay genes not on the panel but on another panel of the study, and
#'     the number of cells set to `NA`
#'   * `skippedAliasGenes`: a `DataFrame` of the `genePanelId` and `gene`
#'     pairs left unchanged by `aliasGuard`
#'   * `unresolvedPanels`: the panel IDs whose gene lists were not found
#'   * `genesOnNoPanel`: the assay genes on none of the study's panels, left
#'     unchanged
#'   * `samplesWithoutPanel`: the sample IDs without a targeted panel
#'   * `totalCellsMasked`: the total number of cells set to `NA`
#'
#' @param mae A `MultiAssayExperiment`, typically from `cBioDataPack`, with
#'   the study's gene panel matrix in `metadata(mae)[["gene_panel_matrix"]]`
#'
#' @param api `cBioPortal()` (optional) The API object used to obtain the gene
#'   list of each panel with `getGenePanel` when `panelGenes` is not given. By
#'   default, `cBioPortal()` is used.
#'
#' @param assayName `character(1)` The name of the discrete copy number assay
#'   in `mae` (default "cna")
#'
#' @param panelCol `character(1)` (optional) The column of the gene panel
#'   matrix that gives each sample's copy number panel. By default, the column
#'   named as `assayName`, or as its suffix after the last `_` (e.g.,
#'   `"cna"` for `"msk_impact_2017_cna"`), or else `"cna"` or `"gistic"`.
#'
#' @param panelGenes `list()` (optional) A named list with one element per
#'   panel ID: a character vector of gene symbols, or a table with
#'   `hugoGeneSymbol` and / or `entrezGeneId` columns as returned by
#'   `getGenePanel`. When given, `api` is not used.
#'
#' @param aliasGuard `logical(1)` Whether to leave unchanged a gene that is
#'   not on a panel but has a non-zero call in a sample on that panel (default
#'   TRUE)
#'
#' @param verbose `logical(1)` Whether to show a summary of the changes
#'   (default TRUE)
#'
#' @return The `MultiAssayExperiment` with the off-panel `0` calls of the copy
#'   number assay set to `NA` and the summary in
#'   `metadata(mae)[["cna_panel_mask_summary"]]`
#'
#' @seealso [cBioDataPack], [getGenePanel]
#'
#' @examples
#' cna <- matrix(
#'     c(0L, 0L, 1L, 0L, -2L, 0L, 0L, 0L, 2L), nrow = 3, byrow = TRUE,
#'     dimnames = list(c("KRAS", "MTAP", "AGO2"), c("S1", "S2", "S3"))
#' )
#' mae <- MultiAssayExperiment(
#'     experiments = ExperimentList(
#'         cna = SummarizedExperiment::SummarizedExperiment(cna)
#'     ),
#'     metadata = list(gene_panel_matrix = S4Vectors::DataFrame(
#'         SAMPLE_ID = c("S1", "S2", "S3"),
#'         cna = c("IMPACT341", "IMPACT341", "IMPACT468")
#'     ))
#' )
#' panels <- list(
#'     IMPACT341 = c("KRAS"),
#'     IMPACT468 = c("KRAS", "MTAP", "AGO2")
#' )
#' res <- maskUnassayedCNA(mae, panelGenes = panels)
#' SummarizedExperiment::assay(res[["cna"]])
#' metadata(res)[["cna_panel_mask_summary"]][["panelsProcessed"]]
#'
#' if (interactive()) {
#'     mae <- cBioDataPack("nsclc_pd1_msk_2018")
#'     mae <- maskUnassayedCNA(mae, api = cBioPortal())
#' }
#'
#' @export
maskUnassayedCNA <- function(
    mae, api = NULL, assayName = "cna", panelCol = NULL, panelGenes = NULL,
    aliasGuard = TRUE, verbose = TRUE
) {
    .checkMaskArgs(mae, assayName, aliasGuard, verbose)
    se <- mae[[assayName]]

    gpm <- metadata(mae)[["gene_panel_matrix"]]
    if (is.null(gpm) || !NROW(gpm)) {
        warning(
            "No 'gene_panel_matrix' in 'metadata(mae)'; returning 'mae'",
            call. = FALSE
        )
        return(mae)
    }
    panelCol <- .checkPanelCol(gpm, assayName, panelCol)
    panels <- .samplePanels(gpm, panelCol, colnames(se))
    if (all(is.na(panels))) {
        warning(
            "No '", assayName, "' samples have a targeted panel in the",
            " 'gene_panel_matrix'; returning 'mae'", call. = FALSE
        )
        return(mae)
    }
    if (!.isMixedCoverage(panels)) {
        if (verbose)
            message(
                "All '", assayName, "' samples are on the same panel;",
                " returning 'mae'"
            )
        return(mae)
    }
    panelIds <- sort(unique(panels[!is.na(panels)]))
    panelGenes <- .resolvePanelGenes(api, panelGenes, panelIds)
    unresolved <- setdiff(panelIds, names(panelGenes))

    mat <- assay(se, 1L)
    if (!is.matrix(mat))
        mat <- as.matrix(mat)
    res <- .maskPanels(mat, .assayGeneIds(se), panels, panelGenes, aliasGuard)
    assay(se, 1L) <- res[["matrix"]]
    mae[[assayName]] <- se

    summ <- list(
        assayName = assayName,
        panelCol = panelCol,
        aliasGuard = aliasGuard,
        panelsProcessed = res[["panelsProcessed"]],
        skippedAliasGenes = res[["skippedAliasGenes"]],
        unresolvedPanels = unresolved,
        genesOnNoPanel = rownames(mat)[!res[["onAnyPanel"]]],
        samplesWithoutPanel = colnames(se)[is.na(panels)],
        totalCellsMasked = sum(res[["panelsProcessed"]][["nCellsMasked"]])
    )
    metadata(mae)[["cna_panel_mask_summary"]] <- summ
    if (verbose)
        .maskMessage(summ)
    mae
}
