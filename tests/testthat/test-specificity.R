test_that("genome matches are counted on both strands", {
    p1 <- "ACGTTGCAAGGCTTAGCCATGA"                       # 22 nt
    g <- DNAStringSet(c(chr1 = paste0(p1, "TTTTTTTTTT", p1, "TTTT"),
        chr2 = paste0("GGGG", as.character(reverseComplement(DNAString(p1))),
            "GGGG")))
    p <- data.frame(READING_PRIMER_SEQUENCE = p1,
        NONREADING_PRIMER_SEQUENCE = "AAAAAAAAAATCATGGCTAAG")
    out <- checkPrimerSpecificity(p, g, verbose = FALSE)
    expect_identical(out$READING_PRIMER_genome_hits, 3L)   # 2 + 1 (minus)
    expect_identical(out$NONREADING_PRIMER_genome_hits, 1L)
    expect_false(out$primer_pair_unique)
    expect_true(checkPrimerSpecificity(p, g, maxHits = 3,
        verbose = FALSE)$primer_pair_unique)
})

test_that("only the 3' end is matched and palindromes count once", {
    pal <- "AAGCTTGATATCAAGCTT"                         # its own reverse complement
    g <- DNAStringSet(c(chr1 = paste0("CC", pal, "ACACACACACTTTTTTTTGG")))
    p <- data.frame(READING_PRIMER_SEQUENCE = paste0("TTTT", pal),
        NONREADING_PRIMER_SEQUENCE = "ACACACACACTTTTTTTT")
    out <- checkPrimerSpecificity(p, g, verbose = FALSE)
    expect_identical(out$READING_PRIMER_genome_hits, 1L)
    expect_true(out$primer_pair_unique)
    expect_identical(checkPrimerSpecificity(p, g, threePrimeLength = 22,
        verbose = FALSE)$READING_PRIMER_genome_hits, 0L)
})

test_that("sequences with an underscore are skipped by default", {
    p1 <- "ACGTTGCAAGGCTTAGCCATGA"
    g <- DNAStringSet(c(chr1 = paste0("TT", p1, "TT"),
        chr1_alt = paste0("TT", p1, "TT")))
    p <- data.frame(READING_PRIMER_SEQUENCE = p1,
        NONREADING_PRIMER_SEQUENCE = "GGGGGGGGGGGGGGGGGG")
    expect_identical(checkPrimerSpecificity(p, g,
        verbose = FALSE)$READING_PRIMER_genome_hits, 1L)
    expect_identical(checkPrimerSpecificity(p, g, chromosomes = names(g),
        verbose = FALSE)$READING_PRIMER_genome_hits, 2L)
    expect_error(checkPrimerSpecificity(p, g, chromosomes = "chrX",
        verbose = FALSE), "not in the genome")
})

test_that("an empty primer table gets the new columns", {
    p <- data.frame(READING_PRIMER_SEQUENCE = character(0),
        NONREADING_PRIMER_SEQUENCE = character(0))
    out <- checkPrimerSpecificity(p, DNAStringSet(c(chr1 = "ACGT")),
        verbose = FALSE)
    expect_true(all(c("READING_PRIMER_genome_hits", "primer_pair_unique") %in%
        names(out)))
})

test_that("the workflow reports and ranks primer uniqueness", {
    skip_if_not(nzchar(findPrimer3()), "primer3_core not available")
    fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
    roi <- system.file("extdata", "example_ROIs.txt", package = "fourCprimeR")
    res <- design4CPrimers(roi, fa, checkSpecificity = TRUE, verbose = FALSE)
    expect_true(all(res$primers$READING_PRIMER_genome_hits >= 1))
    sel <- selectPrimersToOrder(res)
    expect_true("n_ROIs_unique" %in% names(sel$ranking))
    txt <- tempfile(fileext = ".txt"); tsv <- tempfile(fileext = ".tsv")
    sheet <- writeOrderingFiles(sel, txt, tsv)
    expect_true("genome_matches_3prime" %in% names(sheet))
    expect_true(any(grepl("Genome matches", readLines(txt))))
    bk <- grep("backup [0-9]", readLines(txt), value = TRUE)
    expect_true(length(bk) > 0)
    expect_true(all(grepl("unique", bk)))
    alt <- selectPrimersToOrder(res, enzymePair = "NlaIII_BfaI")
    expect_identical(alt$uncovered, "EPOR_3prime")
    f <- tempfile(fileext = ".txt")
    writeOrderingFiles(alt, f, tempfile(fileext = ".tsv"))
    u <- readLines(f)
    u <- u[grep("^  EPOR_3prime: ", u)]
    expect_length(u, 1)
    expect_true(grepl("unique", u))
    off <- design4CPrimers(roi, fa, checkSpecificity = FALSE, verbose = FALSE)
    expect_false("primer_pair_unique" %in% names(off$primers))
    expect_error(design4CPrimers(roi, fa, checkSpecificity = FALSE,
        uniqueOnly = TRUE, verbose = FALSE), "needs checkSpecificity")
})

test_that("non-unique 3' ends are masked in the primer windows", {
    fe <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 300))
    fe$RE1_side <- "left"; fe$fe_name <- "a"
    set.seed(1)
    s <- paste(sample(c("A", "C", "G", "T"), 300, TRUE), collapse = "")
    fe$fe_sequence <- s
    ## a second copy of bases 1-25 makes the minus-strand 18-mers starting at
    ## positions 1-8 non-unique; the right window stays unique
    g <- Biostrings::DNAStringSet(c(chr1 = s, dup = substr(s, 1, 25)))
    m <- fourCprimeR:::.maskNonUnique(fe, g, 18, 1, 35, 50, NULL)
    ch <- strsplit(m$fe_sequence, "")[[1]]
    expect_identical(which(ch %in% c("a", "c", "g", "t")), 1:8)
})

test_that("fragment ends without a unique pair are redesigned", {
    skip_if_not(nzchar(findPrimer3()), "primer3_core not available")
    fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
    roi <- system.file("extdata", "example_ROIs.txt", package = "fourCprimeR")
    g <- Biostrings::readDNAStringSet(fa)
    base <- design4CPrimers(roi, g, checkSpecificity = TRUE,
        redesignNonUnique = FALSE,
        verbose = FALSE)
    ## a fragment end whose pairs all end at RE1 share one reading 3' end;
    ## a second copy of it makes all of them non-unique
    p <- base$primers
    shared <- tapply(substring(p$READING_PRIMER_SEQUENCE,
        nchar(p$READING_PRIMER_SEQUENCE) - 17), p$fe_name,
        function(x) length(unique(x)) == 1)
    target <- names(shared)[shared][1]
    rd <- p$READING_PRIMER_SEQUENCE[p$fe_name == target][1]
    kmer <- substring(rd, nchar(rd) - 17)
    ## named with an underscore like the locus, so both are searched
    g2 <- c(g, Biostrings::DNAStringSet(c(EPOR_dup = paste0(strrep("N", 10),
        kmer, strrep("N", 10)))))
    off <- design4CPrimers(roi, g2, checkSpecificity = TRUE,
        redesignNonUnique = FALSE,
        verbose = FALSE)
    expect_false(any(off$primers$primer_pair_unique[
        off$primers$fe_name == target]))
    on <- design4CPrimers(roi, g2, checkSpecificity = TRUE, verbose = FALSE)
    new <- on$primers[on$primers$fe_name == target &
        on$primers$unique_retry_round == 1, ]
    expect_gt(nrow(new), 0)
    expect_true(all(new$primer_pair_unique))
    expect_false(any(endsWith(new$READING_PRIMER_SEQUENCE, kmer)))
    expect_true(all(new$pair_rank > max(off$primers$pair_rank[
        off$primers$fe_name == target])))
    ## pairs from the first run are kept unchanged
    old <- on$primers[on$primers$unique_retry_round == 0, ]
    expect_identical(old$primer_name, off$primers$primer_name)
    expect_identical(old$READING_PRIMER_SEQUENCE,
        off$primers$READING_PRIMER_SEQUENCE)
})

test_that("progress is reported and arguments are checked", {
    p1 <- "ACGTTGCAAGGCTTAGCCATGA"
    g <- DNAStringSet(c(chr1 = paste0("TT", p1, "TT")))
    p <- data.frame(READING_PRIMER_SEQUENCE = p1,
        NONREADING_PRIMER_SEQUENCE = "GGGGGGGGGGGGGGGGGG")
    msgs <- testthat::capture_messages(checkPrimerSpecificity(p, g))
    expect_match(msgs[1], "Checking 2 primer 3' ends against 1 genome")
    expect_match(msgs[2], "1 of 1 primer pairs are unique")
    expect_error(checkPrimerSpecificity(p, g, threePrimeLength = 5))
    expect_error(checkPrimerSpecificity(p, g, maxHits = 0))
})

test_that("a genome whose sequence names all have underscores is searched", {
    p1 <- "ACGTTGCAAGGCTTAGCCATGA"
    g <- DNAStringSet(c(contig_1 = paste0("TT", p1, "TT"),
        contig_2 = paste0("TT", p1, "TT")))
    p <- data.frame(READING_PRIMER_SEQUENCE = p1,
        NONREADING_PRIMER_SEQUENCE = "GGGGGGGGGGGGGGGGGG")
    expect_identical(checkPrimerSpecificity(p, g,
        verbose = FALSE)$READING_PRIMER_genome_hits, 2L)
    fe <- GenomicRanges::GRanges("contig_1", IRanges::IRanges(1, 26))
    fe$RE1_side <- "left"; fe$fe_name <- "a"
    fe$fe_sequence <- paste0("TT", p1, "TT")
    m <- fourCprimeR:::.maskNonUnique(fe, g, 18, 1, 5, 5, NULL)
    expect_true(grepl("[acgt]", m$fe_sequence))
})

test_that("BSgenome sequences, including masked ones, are searched", {
    skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
    g <- resolveGenome("hg38")
    chrM <- as.character(g[["chrM"]])
    p <- data.frame(READING_PRIMER_SEQUENCE = substr(chrM, 1001, 1020),
        NONREADING_PRIMER_SEQUENCE = as.character(reverseComplement(
            DNAString(substr(chrM, 2001, 2020)))))
    out <- checkPrimerSpecificity(p, g, chromosomes = "chrM",
        verbose = FALSE)
    expect_identical(out$READING_PRIMER_genome_hits, 1L)
    expect_identical(out$NONREADING_PRIMER_genome_hits, 1L)
})

test_that("masked sequences are searched without their masks", {
    s <- DNAString("TTACGTTGCAAGGCTTAGCCATGATT")
    m <- s
    Biostrings::masks(m) <- IRanges::Mask(length(s), start = 3, end = 10)
    expect_s4_class(m, "MaskedDNAString")
    hits <- fourCprimeR:::.countGenomeHits("ACGTTGCAAGGCTTAGCC",
        list(chr1 = m), "chr1")
    expect_identical(unname(hits), 1L)
})

## A stand-in for Primer3 in the redesign step: returns the given table.
fakeDesign <- function(tab) function(fe) tab

test_that("the redesign step leaves tables without problems unchanged", {
    g <- DNAStringSet(c(chr1 = "ACGT"))
    fe <- GenomicRanges::GRanges()
    empty <- data.frame(fe_name = character(0),
        primer_pair_unique = logical(0))
    expect_identical(fourCprimeR:::.redesignNonUnique(empty, fe, g, 18, 1,
        35, 50, NULL, fakeDesign(empty), FALSE), empty)
    ok <- data.frame(fe_name = c("a", "a"), pair_rank = 1:2,
        primer_pair_unique = c(FALSE, TRUE))
    out <- fourCprimeR:::.redesignNonUnique(ok, fe, g, 18, 1, 35, 50, NULL,
        fakeDesign(empty), FALSE)
    expect_identical(out$unique_retry_round, c(0L, 0L))
    expect_identical(out$pair_rank, 1:2)
})

test_that("the redesign step keeps the old pairs when it finds no new one", {
    set.seed(2)
    s <- paste(sample(c("A", "C", "G", "T"), 300, TRUE), collapse = "")
    g <- DNAStringSet(c(chr1 = s))
    fe <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 300))
    fe$RE1_side <- "left"; fe$fe_name <- "a"; fe$fe_sequence <- s
    names(fe) <- "a"
    bad <- data.frame(fe_name = "a", pair_rank = 1L,
        READING_PRIMER_SEQUENCE = substr(s, 1, 20),
        NONREADING_PRIMER_SEQUENCE = substr(s, 200, 220),
        primer_pair_unique = FALSE)
    ## Primer3 finds nothing
    msgs <- testthat::capture_messages(out <- fourCprimeR:::
        .redesignNonUnique(bad, fe, g, 18, 1, 35, 50, NULL,
            fakeDesign(bad[0, ]), TRUE))
    expect_match(msgs, "Redesigning 1 fragment ends")
    expect_identical(out$unique_retry_round, 0L)
    ## Primer3 finds only pairs that are again not unique
    twice <- DNAStringSet(c(chr1 = s, chr2 = substr(s, 1, 30)))
    msgs <- testthat::capture_messages(out <- fourCprimeR:::
        .redesignNonUnique(bad, fe, twice, 18, 1, 35, 50, NULL,
            fakeDesign(bad), TRUE))
    expect_match(msgs[2], "0 of 1 fragment ends gained a unique primer pair")
    expect_identical(nrow(out), 1L)
})

test_that("uniqueOnly drops pairs that are not unique", {
    p1 <- "ACGTTGCAAGGCTTAGCCATGA"
    g <- DNAStringSet(c(chr1 = paste0("TT", p1, "TT", p1, "TT")))
    p <- data.frame(fe_name = c("a", "b"), pair_rank = c(1L, 1L),
        READING_PRIMER_SEQUENCE = c(p1, "GGGGGGGGGGGGGGGGGGGG"),
        NONREADING_PRIMER_SEQUENCE = "CCCCCCCCCCCCCCCCCCCC")
    rownames(p) <- c("x", "y")
    out <- fourCprimeR:::.uniqueness(p, GenomicRanges::GRanges(), g, 18,
        redesign = FALSE, uniqueOnly = TRUE, 35, 50, NULL, verbose = FALSE)
    expect_identical(out$fe_name, "b")
    expect_identical(rownames(out), "1")
})
