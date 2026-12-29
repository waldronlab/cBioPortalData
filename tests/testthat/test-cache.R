test_that("removePackCache finds and removes tarballs cached by URL", {
    cache_dir <- tempfile("cBioCache")
    dir.create(cache_dir)
    old <- options(cBioCache = cache_dir, cBio_URL = "https://example.com/")
    on.exit({
        options(old)
        unlink(cache_dir, recursive = TRUE)
    })

    ## same cache records as downloadStudy(), without the download
    bfc <- BiocFileCache::BiocFileCache(cache_dir)
    studies <- c("acc_tcga", "acc_tcga_gdc")
    tarballs <- file.path(cache_dir, paste0(studies, ".tar.gz"))
    urls <- paste0("https://example.com/", basename(tarballs))
    for (i in seq_along(studies)) {
        writeLines("test", tarballs[[i]])
        BiocFileCache::bfcadd(
            bfc, rname = urls[[i]], fpath = tarballs[[i]], rtype = "local",
            action = "asis", fname = "exact", exact = TRUE
        )
    }

    dry <- removePackCache("acc_tcga", dry.run = TRUE)
    expect_identical(dry[["rname"]], urls[[1L]])
    expect_true(all(file.exists(tarballs)))

    expect_message(removePackCache("acc_tcga", dry.run = FALSE), "removed")
    expect_identical(file.exists(tarballs), c(FALSE, TRUE))
    expect_message(removePackCache("acc_tcga"), "No record found")
})
