test_that("Primer3 output is parsed", {
    out <- c("SEQUENCE_ID=fe1", "SEQUENCE_TEMPLATE=ACGT",
        "PRIMER_PAIR_NUM_RETURNED=1", "PRIMER_PAIR_0_PENALTY=0.5",
        "PRIMER_LEFT_0_SEQUENCE=AAAACCCCGGGGTTTTAC",
        "PRIMER_RIGHT_0_SEQUENCE=GTAAAACCCCGGGGTTTT",
        "PRIMER_LEFT_0=3,18", "PRIMER_RIGHT_0=280,18",
        "PRIMER_LEFT_0_TM=55.1", "PRIMER_RIGHT_0_TM=56.2",
        "PRIMER_PAIR_0_PRODUCT_SIZE=278", "=",
        "SEQUENCE_ID=fe2", "PRIMER_PAIR_NUM_RETURNED=0", "=")
    p <- fourCprimeR:::.parsePrimer3Output(out)
    expect_identical(names(p), "fe1")
    expect_identical(p$fe1$PRIMER_LEFT_pos, 3)
    expect_identical(p$fe1$PRIMER_RIGHT_len, 18)
    expect_equal(p$fe1$PRIMER_LEFT_TM, 55.1)
    expect_equal(p$fe1$PRIMER_PAIR_PENALTY, 0.5)
})

res <- readRDS(system.file("extdata", "example_result.rds",
    package = "fourCprimeR"))

test_that("reading primers point out of the fragment through RE1", {
    sel <- selectPrimersToOrder(res)
    rd <- sel$selected$READING_PRIMER_SEQUENCE
    expect_true(all(startsWith(sel$selected$expected_read_start, rd)))
    expect_true(all(endsWith(sel$selected$expected_read_start,
        sel$firstCutter)))
    expect_true(all(startsWith(sel$selected$READING_PRIMER_SEQUENCE_WITH_OVERHANG,
        adapterTails()[["reading"]])))
})

test_that("an enzyme pair covering all ROIs is chosen", {
    sel <- selectPrimersToOrder(res)
    expect_identical(sel$enzymePair, sel$ranking$RE_pair[1])
    expect_identical(sel$ranking$n_ROIs_covered[1], 2)
    expect_length(sel$uncovered, 0)
    sel2 <- selectPrimersToOrder(res, enzymePair = "NlaIII_BfaI")
    expect_identical(sel2$uncovered, "EPOR_3prime")
    expect_error(selectPrimersToOrder(res, enzymePair = "nope"), "no primers")
})

test_that("ordering files are written", {
    sel <- selectPrimersToOrder(res, enzymePair = "NlaIII_BfaI",
        nEnzymePairs = 1)
    txt <- tempfile(fileext = ".txt")
    tsv <- tempfile(fileext = ".tsv")
    sheet <- writeOrderingFiles(sel, txt, tsv)
    lines <- readLines(txt)
    expect_true(any(grepl("NOT COVERED BY NlaIII_BfaI", lines)))
    expect_true(any(grepl("ORDER \\(5'->3'", lines)))
    expect_identical(nrow(sheet), 2L)
    expect_identical(sheet$primer_type, c("reading", "nonreading"))
    expect_identical(sheet$sequence_5to3, toupper(sheet$sequence_5to3))
    expect_identical(nrow(read.delim(tsv)), 2L)
})

test_that("the next-best enzyme pair is listed as a second choice", {
    sel <- selectPrimersToOrder(res)
    expect_length(sel$additional, 1)
    a <- sel$additional[[1]]
    expect_identical(a$enzymePair, sel$ranking$RE_pair[2])
    expect_true(all(a$selected$RE_pair == a$enzymePair))
    expect_true(all(endsWith(a$selected$expected_read_start, a$firstCutter)))
    txt <- tempfile(fileext = ".txt")
    sheet <- writeOrderingFiles(sel, txt, tempfile(fileext = ".tsv"))
    expect_identical(unique(sheet$choice), c(1L, 2L))
    expect_identical(unique(sheet$enzyme_pair[sheet$choice == 2]),
        a$enzymePair)
    expect_identical(nrow(sheet), 2L * (nrow(sel$selected) +
        nrow(a$selected)))
    lines <- readLines(txt)
    expect_true(any(grepl(paste("PRIMERS TO ORDER, CHOICE 2: enzyme pair",
        a$enzymePair), lines)))
    one <- selectPrimersToOrder(res, nEnzymePairs = 1)
    expect_length(one$additional, 0)
    ## a user-specified pair comes first, the best other pair second
    u <- selectPrimersToOrder(res, enzymePair = "NlaIII_BfaI")
    expect_identical(u$additional[[1]]$enzymePair,
        setdiff(u$ranking$RE_pair, "NlaIII_BfaI")[1])
})

test_that("primer ranges and enzyme summary are consistent", {
    pr <- primerRanges(res$primers)
    expect_length(pr, 2 * nrow(res$primers))
    expect_setequal(unique(pr$primer_type), c("reading", "nonreading"))
    s <- summarizeEnzymePairs(res$primers, names(res$rois),
        res$enzymePairs$name)
    expect_identical(dim(s), c(2L, 6L))
    expect_false(s["EPOR_3prime", "NlaIII_BfaI"])
})

test_that("the full workflow runs with Primer3", {
    skip_if_not(nzchar(findPrimer3()), "primer3_core not available")
    fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
    roi <- system.file("extdata", "example_ROIs.txt", package = "fourCprimeR")
    new <- design4CPrimers(roi, fa, checkSpecificity = TRUE, verbose = FALSE)
    expect_identical(new$primers$READING_PRIMER_SEQUENCE,
        res$primers$READING_PRIMER_SEQUENCE)
    files <- writeResults(new, file.path(tempdir(), "wf"))
    expect_true(all(file.exists(files)))
})

test_that("forced records pin the reading primer on the RE1 site", {
    fe <- GenomicRanges::GRanges("x", IRanges::IRanges(c(1, 1001), c(400, 1400)))
    fe$RE1_side <- c("left", "right")
    fe$fe_name <- c("a", "b")
    fe$fe_sequence <- strrep("ACGT", 100)
    rec <- fourCprimeR:::.primer3Records(fe, 35, 50, c(50, 55, 65), 5,
        forceRE1 = TRUE)
    ## left: 365 nt RE2-end part + 100 N + 35 nt RE1-end part; the reading
    ## primer (Primer3 RIGHT) ends on the first base of the RE1-end part
    expect_true("SEQUENCE_FORCE_RIGHT_END=466" %in% rec[[1]])
    ## right: 50 nt RE2-end part moved to the end; the reading primer
    ## (Primer3 LEFT) ends on the last base of the 350 nt RE1-end part
    expect_true("SEQUENCE_FORCE_LEFT_END=350" %in% rec[[2]])
    tmpl <- sub("^SEQUENCE_TEMPLATE=", "",
        grep("^SEQUENCE_TEMPLATE=", rec[[1]], value = TRUE))
    expect_identical(tmpl, paste0(substr(fe$fe_sequence[1], 36, 400),
        strrep("N", 100), substr(fe$fe_sequence[1], 1, 35)))
    expect_true(all(vapply(rec, function(r) "PRIMER_PICK_ANYWAY=0" %in% r,
        logical(1))))
    free <- fourCprimeR:::.primer3Records(fe, 35, 50, c(50, 55, 65), 5)
    expect_false(any(grepl("FORCE", unlist(free))))
})

test_that("Primer3 scores the oligos that are ordered", {
    skip_if_not(nzchar(findPrimer3()), "primer3_core not available")
    fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
    roi <- system.file("extdata", "example_ROIs.txt", package = "fourCprimeR")
    fe <- findFragmentEnds(roi, fa, verbose = FALSE)
    p <- designPrimers(fe, readingPrimerAtRE1 = "free", verbose = FALSE)
    g <- Biostrings::readDNAStringSet(fa)[[1]]
    genomic <- function(type) vapply(seq_len(nrow(p)), function(i) {
        col <- function(x) p[[paste0(type, "_PRIMER_", x)]][i]
        s <- Biostrings::subseq(g, col("START_coord"), col("END_coord"))
        if (col("strand") == "-") s <- Biostrings::reverseComplement(s)
        as.character(s)
    }, character(1))
    expect_identical(genomic("READING"), p$READING_PRIMER_SEQUENCE)
    expect_identical(genomic("NONREADING"), p$NONREADING_PRIMER_SEQUENCE)
    ## hairpin Tm as Primer3 reports it for the ordered oligo on its own
    rec <- unlist(lapply(seq_len(nrow(p)), function(i) c(
        paste0("SEQUENCE_ID=", i), "PRIMER_TASK=check_primers",
        paste0("SEQUENCE_PRIMER=", p$READING_PRIMER_SEQUENCE[i]),
        "PRIMER_PICK_ANYWAY=1", "PRIMER_PRODUCT_SIZE_RANGE=100-1000",
        "PRIMER_THERMODYNAMIC_TEMPLATE_ALIGNMENT=0", "=")))
    out <- system2(findPrimer3(), stdout = TRUE, input = rec)
    hp <- as.numeric(sub(".*=", "",
        grep("^PRIMER_LEFT_0_HAIRPIN_TH=", out, value = TRUE)))
    expect_equal(hp, p$READING_PRIMER_HAIRPIN_TH, tolerance = 0.01)
})

test_that("reading primer modes behave as documented", {
    skip_if_not(nzchar(findPrimer3()), "primer3_core not available")
    fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
    roi <- system.file("extdata", "example_ROIs.txt", package = "fourCprimeR")
    fe <- findFragmentEnds(roi, fa, verbose = FALSE)
    forced <- designPrimers(fe, readingPrimerAtRE1 = "force", verbose = FALSE)
    free <- designPrimers(fe, readingPrimerAtRE1 = "free", verbose = FALSE)
    prefer <- designPrimers(fe, verbose = FALSE)
    expect_true(all(forced$READING_PRIMER_gap_to_RE1 == 0))
    expect_true(all(endsWith(forced$READING_PRIMER_SEQUENCE,
        fe[forced$fe_name]$first_cutter)))
    expect_true(all(forced$READING_PRIMER_TM >= 50 &
        forced$READING_PRIMER_TM <= 65))
    expect_setequal(unique(prefer$fe_name),
        union(unique(forced$fe_name), unique(free$fe_name)))
    expect_true(all(prefer$reading_primer_mode[prefer$fe_name %in%
        forced$fe_name] == "ends_at_RE1"))
})
