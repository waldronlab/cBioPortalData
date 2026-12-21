## PANEL_A (3 genes) on S1, S2; PANEL_B (5 genes) on S3, S4; S5 has no
## panel. NSD3 has a call on PANEL_A, which lacks it (e.g., listed there as
## WHSC1L1); MLL2 (an old symbol of KMT2D) is on no panel.
.cnaFixture <- function() {
    matrix(
        c(
            0L,  2L,  0L, -2L,  0L,
            0L,  0L,  0L,  0L,  0L,
            -2L, 0L,  0L,  0L,  0L,
            0L,  0L,  2L,  0L,  0L,
            0L,  0L, -1L,  0L,  0L,
            0L,  2L,  0L,  0L,  0L,
            0L,  0L,  0L,  0L,  0L
        ),
        nrow = 7, byrow = TRUE,
        dimnames = list(
            c("KRAS", "TP53", "EGFR", "MTAP", "AGO2", "NSD3", "MLL2"),
            paste0("S", 1:5)
        )
    )
}

.panelFixture <- list(
    PANEL_A = c("KRAS", "TP53", "EGFR"),
    PANEL_B = c("KRAS", "EGFR", "MTAP", "AGO2", "NSD3")
)

.maeFixture <- function(
    cna = .cnaFixture(), assayName = "cna",
    panels = c("PANEL_A", "PANEL_A", "PANEL_B", "PANEL_B", NA),
    rowData = NULL
) {
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(cna), rowData = rowData
    )
    MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(
            stats::setNames(list(se), assayName)
        ),
        metadata = list(gene_panel_matrix = S4Vectors::DataFrame(
            SAMPLE_ID = paste0("S", 1:5),
            mutations = panels,
            cna = panels
        ))
    )
}

.cnaOf <- function(mae, assayName = "cna")
    SummarizedExperiment::assay(mae[[assayName]])

test_that("off-panel 0s become NA and other calls are unchanged", {
    res <- maskUnassayedCNA(
        .maeFixture(), panelGenes = .panelFixture, verbose = FALSE
    )
    m <- .cnaOf(res)
    orig <- .cnaFixture()
    ## MTAP and AGO2 are not on PANEL_A
    expect_true(all(is.na(m[c("MTAP", "AGO2"), c("S1", "S2")])))
    ## on-panel 0s and non-zero calls are untouched
    expect_identical(m[c("KRAS", "EGFR"), ], orig[c("KRAS", "EGFR"), ])
    expect_identical(m["TP53", c("S1", "S2")], orig["TP53", c("S1", "S2")])
    expect_identical(m["MTAP", c("S3", "S4")], orig["MTAP", c("S3", "S4")])
    ## TP53 is not on PANEL_B
    expect_true(all(is.na(m["TP53", c("S3", "S4")])))
    ## the sample without a panel is untouched
    expect_identical(m[, "S5"], orig[, "S5"])
    ## NSD3 has a non-zero call on PANEL_A (S2), so aliasGuard keeps it
    expect_identical(m["NSD3", ], orig["NSD3", ])
    ## MLL2 is on no panel and is left unchanged
    expect_identical(m["MLL2", ], orig["MLL2", ])
    expect_identical(storage.mode(m), "integer")
})

test_that("aliasGuard = FALSE masks 0s of genes with off-panel calls", {
    res <- maskUnassayedCNA(
        .maeFixture(), panelGenes = .panelFixture, aliasGuard = FALSE,
        verbose = FALSE
    )
    m <- .cnaOf(res)
    expect_true(is.na(m["NSD3", "S1"]))
    expect_identical(m["NSD3", "S2"], 2L)
    expect_identical(m["MLL2", ], .cnaFixture()["MLL2", ])
    summ <- S4Vectors::metadata(res)[["cna_panel_mask_summary"]]
    expect_identical(nrow(summ[["skippedAliasGenes"]]), 0L)
    expect_identical(summ[["totalCellsMasked"]], 7L)
    expect_false(summ[["aliasGuard"]])
})

test_that("the summary reports counts and skipped genes", {
    res <- maskUnassayedCNA(
        .maeFixture(), panelGenes = .panelFixture, verbose = FALSE
    )
    summ <- S4Vectors::metadata(res)[["cna_panel_mask_summary"]]
    expect_identical(summ[["assayName"]], "cna")
    expect_identical(summ[["panelCol"]], "cna")
    expect_true(summ[["aliasGuard"]])
    pp <- summ[["panelsProcessed"]]
    expect_identical(pp[["genePanelId"]], c("PANEL_A", "PANEL_B"))
    expect_identical(pp[["nSamples"]], c(2L, 2L))
    expect_identical(pp[["nPanelGenes"]], c(3L, 5L))
    expect_identical(pp[["nGenesOffPanel"]], c(3L, 1L))
    expect_identical(pp[["nCellsMasked"]], c(4L, 2L))
    expect_identical(summ[["totalCellsMasked"]], 6L)
    expect_identical(
        as.data.frame(summ[["skippedAliasGenes"]]),
        data.frame(genePanelId = "PANEL_A", gene = "NSD3")
    )
    expect_identical(summ[["unresolvedPanels"]], character(0L))
    expect_identical(summ[["genesOnNoPanel"]], "MLL2")
    expect_identical(summ[["samplesWithoutPanel"]], "S5")
    expect_message(
        maskUnassayedCNA(.maeFixture(), panelGenes = .panelFixture),
        "Set 6 off-panel 0 calls"
    )
})

test_that("genes are matched on Entrez IDs when symbols differ", {
    cna <- .cnaFixture()
    rownames(cna)[rownames(cna) == "TP53"] <- "TP53_OLD"
    rd <- S4Vectors::DataFrame(
        Hugo_Symbol = rownames(cna),
        Entrez_Gene_Id = c(3845L, 7157L, 1956L, 4507L, 27161L, 54904L, 8085L)
    )
    panels <- list(
        PANEL_A = data.frame(
            hugoGeneSymbol = c("KRAS", "TP53", "EGFR"),
            entrezGeneId = c(3845L, 7157L, 1956L)
        ),
        PANEL_B = data.frame(
            hugoGeneSymbol = c("KRAS", "EGFR", "MTAP", "AGO2", "NSD3"),
            entrezGeneId = c(3845L, 1956L, 4507L, 27161L, 54904L)
        )
    )
    res <- maskUnassayedCNA(
        .maeFixture(cna, rowData = rd), panelGenes = panels, verbose = FALSE
    )
    m <- .cnaOf(res)
    ## TP53_OLD matches PANEL_A by Entrez ID: kept there, masked on PANEL_B
    panelA <- c("S1", "S2")
    expect_identical(m["TP53_OLD", panelA], cna["TP53_OLD", panelA])
    expect_true(all(is.na(m["TP53_OLD", c("S3", "S4")])))
    expect_true(all(is.na(m[c("MTAP", "AGO2"), c("S1", "S2")])))
    ## on symbols alone, TP53_OLD is on no panel and is left unchanged
    res <- maskUnassayedCNA(
        .maeFixture(cna), panelGenes = .panelFixture, verbose = FALSE
    )
    expect_identical(.cnaOf(res)["TP53_OLD", ], cna["TP53_OLD", ])
    summ <- S4Vectors::metadata(res)[["cna_panel_mask_summary"]]
    expect_true("TP53_OLD" %in% summ[["genesOnNoPanel"]])
})

test_that("an API-mode assay name finds its gene panel matrix column", {
    mae <- .maeFixture(assayName = "study_cna")
    res <- maskUnassayedCNA(
        mae, assayName = "study_cna", panelGenes = .panelFixture,
        verbose = FALSE
    )
    m <- .cnaOf(res, "study_cna")
    expect_true(all(is.na(m[c("MTAP", "AGO2"), c("S1", "S2")])))
    summ <- S4Vectors::metadata(res)[["cna_panel_mask_summary"]]
    expect_identical(summ[["panelCol"]], "cna")
    expect_error(
        maskUnassayedCNA(mae, panelGenes = .panelFixture),
        "'assayName' must be one of"
    )
    expect_error(
        maskUnassayedCNA(
            mae, assayName = "study_cna", panelCol = "missing",
            panelGenes = .panelFixture
        ),
        "'panelCol' must be a column"
    )
})

test_that("studies without a gene panel matrix or with one panel are kept", {
    mae <- .maeFixture()
    S4Vectors::metadata(mae) <- list()
    expect_warning(
        res <- maskUnassayedCNA(mae, panelGenes = .panelFixture),
        "No 'gene_panel_matrix'"
    )
    expect_identical(res, mae)

    mae <- .maeFixture(panels = rep("PANEL_B", 5L))
    expect_message(
        res <- maskUnassayedCNA(mae, panelGenes = .panelFixture),
        "same panel"
    )
    expect_identical(res, mae)

    mae <- .maeFixture(panels = rep(NA_character_, 5L))
    expect_warning(
        res <- maskUnassayedCNA(mae, panelGenes = .panelFixture),
        "No 'cna' samples have a targeted panel"
    )
    expect_identical(res, mae)
})

test_that("untargeted panel entries are not masked", {
    mae <- .maeFixture(panels = c("PANEL_A", "NA", "-", "", "PANEL_B"))
    res <- maskUnassayedCNA(mae, panelGenes = .panelFixture, verbose = FALSE)
    m <- .cnaOf(res)
    untargeted <- c("S2", "S3", "S4")
    expect_identical(m[, untargeted], .cnaFixture()[, untargeted])
    expect_true(is.na(m["MTAP", "S1"]))
    summ <- S4Vectors::metadata(res)[["cna_panel_mask_summary"]]
    expect_identical(summ[["samplesWithoutPanel"]], c("S2", "S3", "S4"))
})

test_that("panel genes come from the API, and unknown panels are skipped", {
    calls <- character(0L)
    local_mocked_bindings(
        getGenePanel = function(api, genePanelId) {
            calls <<- c(calls, genePanelId)
            if (identical(genePanelId, "PANEL_X"))
                stop("404")
            tibble::tibble(hugoGeneSymbol = .panelFixture[[genePanelId]])
        }
    )
    mae <- .maeFixture(
        panels = c("PANEL_A", "PANEL_A", "PANEL_B", "PANEL_B", "PANEL_X")
    )
    expect_warning(
        res <- maskUnassayedCNA(mae, api = "api", verbose = FALSE),
        "Gene lists not found for panels: PANEL_X"
    )
    expect_identical(calls, c("PANEL_A", "PANEL_B", "PANEL_X"))
    m <- .cnaOf(res)
    expect_true(all(is.na(m[c("MTAP", "AGO2"), c("S1", "S2")])))
    expect_identical(m[, "S5"], .cnaFixture()[, "S5"])
    summ <- S4Vectors::metadata(res)[["cna_panel_mask_summary"]]
    expect_identical(summ[["unresolvedPanels"]], "PANEL_X")
    expect_identical(
        summ[["panelsProcessed"]][["genePanelId"]], c("PANEL_A", "PANEL_B")
    )
})

test_that(".adviseCNAPanels flags studies with several CNA panels", {
    expect_message(
        expect_true(.adviseCNAPanels(.maeFixture())),
        "different gene panels"
    )
    expect_silent(
        expect_false(.adviseCNAPanels(.maeFixture(panels = rep("P", 5L))))
    )
    mae <- .maeFixture()
    S4Vectors::metadata(mae) <- list()
    expect_silent(expect_false(.adviseCNAPanels(mae)))
})
