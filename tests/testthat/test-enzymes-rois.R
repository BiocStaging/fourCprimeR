test_that("enzyme pairs are validated", {
    ep <- defaultEnzymePairs()
    expect_s3_class(ep, "data.frame")
    expect_identical(ep$firstCutter[ep$name == "DpnII_BfaI"], "GATC")
    expect_error(makeEnzymePairs("x", "GAXC", "CTAG"), "DNA")
    expect_error(makeEnzymePairs(c("a", "a"), c("GATC", "GATC"),
        c("CTAG", "CTAG")), "unique")
    expect_identical(makeEnzymePairs("x", "gatc", "ctag")$firstCutter, "GATC")
})

test_that("enzymes can be given by name", {
    ep <- makeEnzymePairs(firstCutter = c("HindIII", "dpnii"),
        secondCutter = c("DpnII", "CTAG"))
    expect_identical(ep$name, c("HindIII_DpnII", "dpnii_CTAG"))
    expect_identical(ep$firstCutter, c("AAGCTT", "GATC"))
    expect_identical(ep$secondCutter, c("GATC", "CTAG"))
    expect_identical(makeEnzymePairs("DpnII_BfaI", "DpnII", "BfaI"),
        makeEnzymePairs("DpnII_BfaI", "GATC", "CTAG"))
    known <- knownEnzymes()
    expect_true(all(grepl("^[ACGT]+$", known)))
    expect_false(anyDuplicated(names(known)) > 0)
    expect_true(all(defaultEnzymePairs()$secondCutter %in% known))
    expect_error(makeEnzymePairs("x", "NotAnEnzyme", "CTAG"), "knownEnzymes")
})

test_that("ROI coordinates are parsed", {
    df <- data.frame(ROI_name = c(" my roi ", "b"),
        coordinates = c("chr1:1,000-2,000", "chr2:500"))
    gr <- prepareROIs(df, distanceTolerated = 100)
    expect_identical(names(gr), c("my_roi", "b"))
    expect_identical(start(gr), c(1000L, 500L))
    expect_identical(end(gr), c(2000L, 500L))
    expect_identical(gr$distance_tolerated, c(100, 100))
    expect_error(prepareROIs(data.frame(ROI_name = "a",
        coordinates = "chr1-5")), "cannot parse")
    expect_error(prepareROIs(data.frame(chr = "chr1", start = 1, end = 10)),
        "ROI_name.*coordinates.*missing: ROI_name, coordinates")
    expect_error(prepareROIs(data.frame(ROI_name = character(0),
        coordinates = character(0))), "no ROIs")
})

test_that("ROI files are read", {
    f <- system.file("extdata", "example_ROIs.txt", package = "fourCprimeR")
    tab <- readROIs(f)
    expect_identical(colnames(tab), c("ROI_name", "coordinates"))
    gr <- prepareROIs(f)
    expect_length(gr, 2)
    expect_identical(as.character(Seqinfo::seqnames(gr)),
        rep("EPOR_locus", 2))
})

test_that("BED ROI files are read", {
    bed <- tempfile(fileext = ".bed")
    writeLines(c("track name=rois", "# comment",
        "chr1\t999\t2000\tmy roi\t0\t+", "chr2\t499\t500", ""), bed)
    tab <- readROIs(bed)
    expect_identical(tab$ROI_name, c("my_roi", "chr2:500-500"))
    expect_identical(tab$coordinates, c("chr1:1000-2000", "chr2:500-500"))
    gr <- prepareROIs(bed, distanceTolerated = 50)
    expect_identical(start(gr), c(1000L, 500L))
    expect_identical(end(gr), c(2000L, 500L))
    expect_identical(gr$distance_tolerated, c(50, 50))
    writeLines("chr1\t2000\t1000", bed)
    expect_error(readROIs(bed), "larger than start")
    ## the fourCprimeR format with a distance column is not taken for BED
    txt <- tempfile()
    writeLines("a\tchr1:1000-2000\t300", txt)
    expect_identical(readROIs(txt)$distance_tolerated, 300L)
})
