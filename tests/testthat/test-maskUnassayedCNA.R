.cnaExample <- function() {
    matrix(
        c(
            0L, 0L, -2L, 0L, NA_integer_,
            2L, 0L,  0L, 2L,  0L,
            0L, 2L,  0L, 0L,  0L,
            0L, 0L,  2L, 0L,  0L
        ),
        nrow = 4, byrow = TRUE,
        dimnames = list(
            c("MTAP", "KRAS", "NSD3", "AGO2"),
            c("S1", "S2", "S3", "S4", "S5")
        )
    )
}
.panelsExample <- c(S1 = "P341", S2 = "P341", S3 = "P468", S4 = "P468")
.genesExample <- list(
    P341 = c("KRAS", "WHSC1L1"),
    P468 = c("KRAS", "MTAP", "NSD3", "AGO2")
)

test_that(".maskCNAMatrix masks zeros of genes off a sample's panel", {
    res <- .maskCNAMatrix(.cnaExample(), .panelsExample, .genesExample)
    m <- res[["matrix"]]
    ## MTAP and AGO2 are not on P341: its zeros become NA
    expect_true(all(is.na(m[c("MTAP", "AGO2"), c("S1", "S2")])))
    ## calls on the panel are unchanged
    expect_identical(m["MTAP", "S3"], -2L)
    expect_identical(m["MTAP", "S4"], 0L)
    expect_identical(m["AGO2", "S3"], 2L)
    ## KRAS is on both panels
    expect_identical(m["KRAS", ], .cnaExample()["KRAS", ])
    ## S5 has no panel and is left alone
    expect_identical(m[, "S5"], .cnaExample()[, "S5"])
    ## NSD3 has a non-zero call on P341 (as WHSC1L1), so it is skipped
    expect_identical(m["NSD3", ], .cnaExample()["NSD3", ])
    s <- res[["summary"]]
    expect_identical(s[["masked"]], 4L)
    expect_identical(s[["genes"]], c("MTAP", "AGO2"))
    expect_identical(s[["skipped"]], "NSD3")
})

test_that(".maskCNAMatrix masks NSD3 when skipNonZero = FALSE", {
    res <- .maskCNAMatrix(
        .cnaExample(), .panelsExample, .genesExample, skipNonZero = FALSE
    )
    expect_true(is.na(res[["matrix"]]["NSD3", "S1"]))
    expect_identical(res[["matrix"]]["NSD3", "S2"], 2L)
    expect_identical(res[["summary"]][["masked"]], 5L)
})

test_that(".maskCNAMatrix leaves data without known panels unchanged", {
    res <- .maskCNAMatrix(.cnaExample(), c(S1 = "OTHER"), .genesExample)
    expect_identical(res[["matrix"]], .cnaExample())
    expect_identical(res[["summary"]][["masked"]], 0L)
})

test_that("maskUnassayedCNA updates the CNA assay of a MultiAssayExperiment", {
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(cna = .cnaExample())
    )
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(cna = se),
        metadata = list(gene_panel_matrix = S4Vectors::DataFrame(
            SAMPLE_ID = paste0("S", 1:5),
            mutations = c("P341", "P341", "P468", "P468", NA),
            cna = c("P341", "P341", "P468", "P468", NA)
        ))
    )
    out <- maskUnassayedCNA(mae, panelGenes = .genesExample)
    m <- SummarizedExperiment::assay(out[["cna"]])
    expect_true(all(is.na(m[c("MTAP", "AGO2"), c("S1", "S2")])))
    expect_identical(S4Vectors::metadata(out)[["maskUnassayedCNA"]][["masked"]], 4L)
    expect_warning(
        maskUnassayedCNA(MultiAssayExperiment::MultiAssayExperiment(
            experiments = MultiAssayExperiment::ExperimentList(cna = se)
        ), panelGenes = .genesExample),
        "gene_panel_matrix"
    )
})
