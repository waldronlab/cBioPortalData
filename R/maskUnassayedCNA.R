## Set to NA the 0 calls of genes that a sample's gene panel did not assay.
## `cna` is a genes x samples matrix of discrete calls with gene symbols as row
## names, `samplePanels` a named character vector (sample ID -> panel ID) and
## `panelGenes` a named list (panel ID -> gene symbols). A gene is masked only
## in samples whose panel lacks it, and only where it is on at least one other
## panel in the data. With `skipNonZero = TRUE`, a gene that has a non-zero
## call in any sample whose panel lacks it is left alone: the call shows it was
## measured there (for example under an older gene symbol).
.maskCNAMatrix <- function(cna, samplePanels, panelGenes, skipNonZero = TRUE) {
    if (!is.matrix(cna) || is.null(rownames(cna)) || is.null(colnames(cna)))
        stop("'cna' must be a matrix with gene row names and sample column names")
    genes <- toupper(trimws(rownames(cna)))
    panelSets <- lapply(panelGenes, function(g) unique(toupper(trimws(g))))
    panelOf <- unname(as.character(samplePanels[colnames(cna)]))
    panels <- intersect(unique(panelOf[!is.na(panelOf)]), names(panelSets))
    summary <- list(
        masked = 0L, genes = character(0L), skipped = character(0L),
        panels = panels
    )
    if (!length(panels))
        return(list(matrix = cna, summary = summary))
    panelCols <- lapply(
        stats::setNames(panels, panels), function(p) which(panelOf %in% p)
    )
    for (i in seq_along(genes)) {
        onPanel <- vapply(
            panels, function(p) genes[[i]] %in% panelSets[[p]], logical(1L)
        )
        if (all(onPanel) || !any(onPanel))
            next
        off <- unlist(panelCols[!onPanel], use.names = FALSE)
        vals <- cna[i, off]
        if (skipNonZero && any(!is.na(vals) & vals != 0)) {
            summary[["skipped"]] <- c(summary[["skipped"]], rownames(cna)[i])
            next
        }
        zero <- !is.na(vals) & vals == 0
        if (any(zero)) {
            cna[i, off[zero]] <- NA
            summary[["masked"]] <- summary[["masked"]] + sum(zero)
            summary[["genes"]] <- c(summary[["genes"]], rownames(cna)[i])
        }
    }
    list(matrix = cna, summary = summary)
}

#' Mark discrete copy number calls of genes a panel did not assay as missing
#'
#' @description In studies sequenced on more than one targeted gene panel,
#'   the discrete copy number file (`data_cna.txt`) often holds `0` for a
#'   gene that a sample's panel did not include. In the cBioPortal file
#'   format `0` is a measured diploid call, so such samples are counted as
#'   unaltered for that gene. `maskUnassayedCNA` uses the study's gene panel
#'   matrix to set those calls to `NA`.
#'
#' @details A gene is masked only in samples whose CNA panel does not include
#'   it, and only when it is on at least one other panel in the study. Non-zero
#'   calls are never changed. With `skipNonZero = TRUE` (default), a gene with
#'   any non-zero call in a sample whose panel lacks it is left unchanged,
#'   because the call shows the gene was measured there (for example, under a
#'   previous gene symbol). The counts of what was changed are stored in
#'   `metadata(mae)[["maskUnassayedCNA"]]`.
#'
#' @param mae A `MultiAssayExperiment` from `cBioDataPack` that holds the
#'   study's gene panel matrix in its metadata.
#' @param api `cBioPortal()` The API object used to obtain panel gene lists
#'   with `getGenePanel` when `panelGenes` is not given.
#' @param assayName `character(1)` The name of the discrete copy number assay
#'   (default "cna").
#' @param panelGenes `list()` (optional) A named list of character vectors of
#'   gene symbols, one per gene panel ID. When given, `api` is not used.
#' @param skipNonZero `logical(1)` Whether to leave a gene unchanged when it
#'   has a non-zero call in a sample whose panel lacks it (default TRUE).
#' @param panelMatrix `character(1)` The name of the gene panel matrix in
#'   `metadata(mae)` (default "gene_panel_matrix").
#'
#' @return The `MultiAssayExperiment` with the copy number assay updated.
#'
#' @examples
#' if (interactive()) {
#'     cbio <- cBioPortal()
#'     mae <- cBioDataPack("nsclc_pd1_msk_2018")
#'     maskUnassayedCNA(mae, api = cbio)
#' }
#'
#' @export
maskUnassayedCNA <- function(
    mae, api, assayName = "cna", panelGenes = NULL, skipNonZero = TRUE,
    panelMatrix = "gene_panel_matrix"
) {
    md <- metadata(mae)
    gpm <- md[[panelMatrix]]
    if (is.null(gpm)) {
        warning("No '", panelMatrix, "' in metadata(mae); returning 'mae'")
        return(mae)
    }
    if (!assayName %in% names(mae))
        stop("Assay '", assayName, "' not found in 'mae'")
    gpmNames <- names(gpm)
    idCol <- gpmNames[toupper(gpmNames) == "SAMPLE_ID"][1L]
    cnaCol <- grep("cna", gpmNames, ignore.case = TRUE, value = TRUE)[1L]
    if (is.na(idCol) || is.na(cnaCol)) {
        warning("No SAMPLE_ID or CNA panel column in '", panelMatrix,
            "'; returning 'mae'")
        return(mae)
    }
    samplePanels <- stats::setNames(
        as.character(gpm[[cnaCol]]), as.character(gpm[[idCol]])
    )
    samplePanels <- samplePanels[
        !is.na(samplePanels) & nzchar(samplePanels) & samplePanels != "NA"
    ]
    panelIds <- unique(unname(samplePanels))
    if (is.null(panelGenes)) {
        if (missing(api))
            stop("Provide 'panelGenes' or a valid 'api' from 'cBioPortal()'")
        panelGenes <- lapply(stats::setNames(panelIds, panelIds), function(p)
            as.character(getGenePanel(api, genePanelId = p)[["hugoGeneSymbol"]])
        )
    }
    se <- mae[[assayName]]
    res <- .maskCNAMatrix(
        assay(se), samplePanels, panelGenes, skipNonZero = skipNonZero
    )
    assay(se) <- res[["matrix"]]
    mae[[assayName]] <- se
    md[["maskUnassayedCNA"]] <- res[["summary"]]
    metadata(mae) <- md
    mae
}
