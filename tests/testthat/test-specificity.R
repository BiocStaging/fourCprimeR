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
