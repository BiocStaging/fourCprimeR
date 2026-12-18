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

test_that("only palindromic recognition sites are accepted", {
    ## IUPAC palindromes are accepted
    ep <- makeEnzymePairs(firstCutter = c("GANTC", "RGATCY"),
        secondCutter = c("CTNAG", "TTAA"))
    expect_identical(ep$firstCutter, c("GANTC", "RGATCY"))
    expect_true(all(fourCprimeR:::.isPalindromicSite(knownEnzymes())))
    expect_identical(fourCprimeR:::.isPalindromicSite(
        c("GATC", "GANTC", "GAGTC", "GATCN", "ACNGT")),
        c(TRUE, TRUE, FALSE, FALSE, TRUE))
    ## non-palindromic sites, given directly or in a table, are rejected
    expect_error(makeEnzymePairs(firstCutter = "GAGTC", secondCutter = "GATC"),
        "not palindromic: GAGTC")
    expect_error(makeEnzymePairs(firstCutter = c("GATC", "CATG"),
        secondCutter = c("GGTGA", "GGTGA")), "not palindromic: GGTGA\\.")
    tab <- data.frame(firstCutter = "GATC", secondCutter = "CCTC")
    fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
    roiFile <- system.file("extdata", "example_ROIs.txt",
        package = "fourCprimeR")
    expect_error(findFragmentEnds(roiFile, fa, tab, verbose = FALSE),
        "not palindromic: CCTC")
})

test_that("enzyme pair tables are checked", {
    expect_error(fourCprimeR:::.checkEnzymePairs(list(a = 1)), "data.frame")
    expect_error(fourCprimeR:::.checkEnzymePairs(
        data.frame(firstCutter = "GATC")), "data.frame")
    tab <- data.frame(firstCutter = "GATC", secondCutter = "CTAG")
    expect_identical(fourCprimeR:::.checkEnzymePairs(tab)$name, "GATC_CTAG")
    expect_error(makeEnzymePairs(c("a", "b"), "GATC", "CTAG"), "equal length")
})

test_that("ROI files with a header are read", {
    f <- tempfile()
    writeLines(c("ROI_name\tcoordinates\tdistance_tolerated",
        "a\tchr1:100-200\t50"), f)
    tab <- readROIs(f, header = TRUE)
    expect_identical(tab$distance_tolerated, 50L)
    writeLines(c("name\tcoords", "a\tchr1:100-200"), f)
    expect_error(readROIs(f, header = TRUE), "invalid column names")
})

test_that("malformed ROI input is rejected", {
    f <- tempfile()
    writeLines(c("# only comments", "", "track name=x"), f)
    expect_error(readROIs(f), "no ROIs")
    writeLines("a\tchr1:1-10\t5\textra", f)
    expect_error(readROIs(f), "2 or 3 tab-separated columns")
    expect_error(prepareROIs(42), "file path, a data.frame or a GRanges")
    expect_error(prepareROIs(data.frame(ROI_name = c("a", "a"),
        coordinates = c("chr1:1-10", "chr1:20-30"))), "unique")
    expect_error(prepareROIs(data.frame(ROI_name = "a",
        coordinates = "chr1:1-10", distance_tolerated = -1)), "non-negative")
    expect_error(prepareROIs(data.frame(ROI_name = "a",
        coordinates = "chr1:20-10")), "must not be smaller")
})

test_that("ROIs can be given as a GRanges", {
    gr <- GenomicRanges::GRanges(c("chr1", "chr2"),
        IRanges::IRanges(c(100, 500), width = 10))
    expect_error(prepareROIs(gr), "must be named")
    names(gr) <- c("a", "b")
    out <- prepareROIs(gr, distanceTolerated = 300)
    expect_identical(out$distance_tolerated, c(300, 300))
    gr$distance_tolerated <- c(50, NA)
    gr$other <- 1:2
    out <- prepareROIs(gr, distanceTolerated = 300)
    expect_identical(out$distance_tolerated, c(50, 300))
    expect_identical(colnames(S4Vectors::mcols(out)), "distance_tolerated")
})

test_that("genomes are resolved from objects, files and names", {
    fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
    g <- resolveGenome(fa)
    expect_s4_class(g, "DNAStringSet")
    expect_identical(names(g), "EPOR_locus")
    expect_identical(resolveGenome(g), g)
    expect_identical(fourCprimeR:::.genomeSeqlengths(g),
        c(EPOR_locus = 120000L))
    expect_identical(unname(fourCprimeR:::.getSequence(g, "EPOR_locus", 1,
        10)), substr(as.character(g[[1]]), 1, 10))
    unnamed <- Biostrings::DNAStringSet("ACGT")
    expect_error(resolveGenome(unnamed), "must be named")
    expect_error(resolveGenome(1), "must be a BSgenome")
    expect_error(resolveGenome("BSgenome.Nonexistent.UCSC.xx1"),
        "is not installed")
})

test_that("BSgenome genomes are used by name and as objects", {
    skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
    g <- resolveGenome("hg38")
    expect_s4_class(g, "BSgenome")
    expect_identical(resolveGenome(g), g)
    expect_identical(resolveGenome("BSgenome.Hsapiens.UCSC.hg38"), g)
    expect_identical(fourCprimeR:::.genomeSeqlengths(g)[["chrM"]], 16569L)
    expect_identical(fourCprimeR:::.getSequence(g, "chrM", 1, 10),
        "GATCACAGGT")
})
