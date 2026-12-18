#' Check primers for genome-wide uniqueness
#'
#' Counts, for every reading and non-reading primer, how often its 3' end
#' occurs in the genome. Primer3 checks each primer only against its own
#' fragment end, so a primer that also matches elsewhere in the genome can
#' prime off-target products. The 3'-terminal `threePrimeLength` nucleotides
#' of each gene-specific primer sequence are matched exactly, on both strands,
#' against every genome sequence; the 3' end is what DNA polymerase extends,
#' so it governs off-target priming.
#'
#' @param primers A primer table from [designPrimers()].
#' @param genome The genome the primers were designed on: a `BSgenome`, a
#'     named `DNAStringSet`, a FASTA path or a genome name (see
#'     [resolveGenome()]).
#' @param threePrimeLength Number of 3'-terminal nucleotides to match. The
#'     default, 18, is the shortest primer length, so for 18 nt primers the
#'     whole primer is matched. A random 18-mer is expected about 0.02 times
#'     in a 3 Gb genome (both strands), so a second exact match almost always
#'     means a repeat or duplication.
#' @param maxHits Highest number of genome matches for a primer to count as
#'     unique (default 1: only its own site).
#' @param chromosomes Names of the genome sequences to search. The default,
#'     `NULL`, uses every sequence whose name has no underscore, which skips
#'     the alternative haplotypes, unplaced and patch sequences of UCSC
#'     assemblies; they repeat parts of the main chromosomes and would make
#'     unique primers look duplicated.
#' @param verbose Logical; print progress messages.
#'
#' @return `primers`, as a `DataFrame`, with three more columns:
#'     `READING_PRIMER_genome_hits`, `NONREADING_PRIMER_genome_hits` (number
#'     of sites matching the primer's 3' end, counting both strands) and
#'     `primer_pair_unique` (`TRUE` when both primers have at most `maxHits`
#'     sites). When `genome` is a single locus, uniqueness is only within that
#'     locus.
#'
#' @examples
#' g <- Biostrings::DNAStringSet(c(chr1 = paste0("ACGTTGCAAGGCTTAGCCATGA",
#'     "TTTTTTTTTTACGTTGCAAGGCTTAGCCATGATTTT")))
#' p <- data.frame(READING_PRIMER_SEQUENCE = "ACGTTGCAAGGCTTAGCCATGA",
#'     NONREADING_PRIMER_SEQUENCE = "AAAAAAAAAATCATGGCTAAG")
#' checkPrimerSpecificity(p, g)
#'
#' @export
checkPrimerSpecificity <- function(primers, genome, threePrimeLength = 18,
    maxHits = 1, chromosomes = NULL, verbose = TRUE) {
    stopifnot(threePrimeLength >= 8, maxHits >= 1)
    .toDataFrame(.specificity(.toPlain(primers), genome, threePrimeLength,
        maxHits, chromosomes, verbose))
}

#' The work of checkPrimerSpecificity(), on a data.frame
#'
#' @param primers A `data.frame` of primer pairs.
#' @param genome,threePrimeLength,maxHits,chromosomes,verbose See
#'     [checkPrimerSpecificity()].
#' @return `primers` with the three uniqueness columns added.
#' @noRd
.specificity <- function(primers, genome, threePrimeLength = 18,
    maxHits = 1, chromosomes = NULL, verbose = TRUE) {
    if (nrow(primers) == 0) {
        primers$READING_PRIMER_genome_hits <- integer(0)
        primers$NONREADING_PRIMER_genome_hits <- integer(0)
        primers$primer_pair_unique <- logical(0)
        return(primers)
    }
    genome <- resolveGenome(genome)
    seqs <- names(.genomeSeqlengths(genome))
    if (is.null(chromosomes)) {
        chromosomes <- seqs[!grepl("_", seqs)]
        if (length(chromosomes) == 0) chromosomes <- seqs
    }
    missing <- setdiff(chromosomes, seqs)
    if (length(missing))
        stop("sequences not in the genome: ", paste(missing, collapse = ", "))
    tails <- function(x) substr(x, pmax(1, nchar(x) - threePrimeLength + 1),
        nchar(x))
    rd <- toupper(tails(primers$READING_PRIMER_SEQUENCE))
    nr <- toupper(tails(primers$NONREADING_PRIMER_SEQUENCE))
    if (verbose)
        message("Checking ", length(unique(c(rd, nr))), " primer 3' ends ",
            "against ", length(chromosomes), " genome sequences")
    hits <- .countGenomeHits(unique(c(rd, nr)), genome, chromosomes)
    primers$READING_PRIMER_genome_hits <- unname(hits[rd])
    primers$NONREADING_PRIMER_genome_hits <- unname(hits[nr])
    primers$primer_pair_unique <-
        primers$READING_PRIMER_genome_hits <= maxHits &
        primers$NONREADING_PRIMER_genome_hits <= maxHits
    if (verbose)
        message(sum(primers$primer_pair_unique), " of ", nrow(primers),
            " primer pairs are unique in the genome")
    primers
}

#' Count exact genome matches of DNA patterns
#'
#' Counts matches on both strands of the given sequences. A palindromic
#' pattern matches both strands at the same site, so it is counted once per
#' site.
#' @param patterns Character vector of unique DNA patterns.
#' @param genome A `BSgenome` or a named `DNAStringSet`.
#' @param chromosomes Names of the sequences to search.
#' @return An integer vector of match counts, named by pattern.
#' @noRd
.countGenomeHits <- function(patterns, genome, chromosomes) {
    n <- setNames(integer(length(patterns)), patterns)
    for (w in unique(nchar(patterns))) {
        pw <- patterns[nchar(patterns) == w]
        dict <- DNAStringSet(pw)
        rc <- reverseComplement(dict)
        pal <- as.character(rc) == pw
        pdF <- Biostrings::PDict(dict)
        pdR <- if (any(!pal)) Biostrings::PDict(rc[!pal]) else NULL
        for (chr in chromosomes) {
            s <- genome[[chr]]
            if (is(s, "MaskedDNAString")) s <- Biostrings::unmasked(s)
            n[pw] <- n[pw] + Biostrings::countPDict(pdF, s)
            if (!is.null(pdR))
                n[pw[!pal]] <- n[pw[!pal]] + Biostrings::countPDict(pdR, s)
        }
    }
    n
}

#' Redesign primers for fragment ends without a unique primer pair
#'
#' Fragment ends where every primer pair includes a primer that is not
#' unique get one more Primer3 run in which no primer may have a non-unique
#' 3' end: every 3'-terminal `threePrimeLength`-mer that a primer in either
#' window could end with is counted in the genome, the 3'-end bases of the
#' non-unique ones are written in lower case, and Primer3's lower-case
#' masking rejects primers ending on them. The unique pairs found are added
#' after the fragment end's existing pairs (column `unique_retry_round` = 1).
#' @param primers A primer table from [checkPrimerSpecificity()].
#' @param fragEnds The `GRanges` of fragment ends.
#' @param genome A resolved genome.
#' @param threePrimeLength,maxHits,chromosomes See
#'     [checkPrimerSpecificity()].
#' @param distanceReading,distanceNonreading See [designPrimers()].
#' @param design Function that designs primers for a `GRanges` of fragment
#'     ends with masking.
#' @param verbose Logical; print progress messages.
#' @return `primers` with column `unique_retry_round` and any new unique
#'     pairs.
#' @noRd
.redesignNonUnique <- function(primers, fragEnds, genome, threePrimeLength,
    maxHits, distanceReading, distanceNonreading, chromosomes, design,
    verbose) {
    if (nrow(primers) == 0) return(primers)
    primers$unique_retry_round <- 0L
    ok <- tapply(primers$primer_pair_unique, primers$fe_name, any)
    need <- names(ok)[!ok]
    if (length(need) == 0) return(primers)
    if (verbose)
        message("Redesigning ", length(need), " fragment ends without a ",
            "unique primer pair, excluding non-unique 3' ends")
    fe <- .maskNonUnique(fragEnds[need], genome, threePrimeLength, maxHits,
        distanceReading, distanceNonreading, chromosomes)
    new <- design(fe)
    if (nrow(new) == 0) return(primers)
    new <- .specificity(new, genome, threePrimeLength, maxHits,
        chromosomes, verbose = FALSE)
    new <- new[new$primer_pair_unique, , drop = FALSE]
    if (verbose)
        message(length(unique(new$fe_name)), " of ", length(need),
            " fragment ends gained a unique primer pair")
    if (nrow(new) == 0) return(primers)
    last <- tapply(primers$pair_rank, primers$fe_name, max)
    new$pair_rank <- unname(last[new$fe_name]) + new$pair_rank
    new$primer_name <- paste(new$fe_name, new$pair_rank, sep = "_primer_")
    new$unique_retry_round <- 1L
    primers <- .rbindFill(list(primers, new))
    primers <- primers[order(match(primers$fe_name, unique(primers$fe_name)),
        primers$pair_rank), , drop = FALSE]
    rownames(primers) <- NULL
    primers
}

#' Mask bases where a primer would end in a non-unique k-mer
#'
#' Writes `fe_sequence` in upper case except the bases where a primer's 3'
#' end would give a non-unique 3'-terminal k-mer. Primer3 LEFT primers (plus
#' strand) sit at the right end of the fragment end within its window and end
#' on their last base; RIGHT primers (minus strand) sit at the left end and
#' end on their first base, so their k-mer is the reverse complement.
#' @param fragEnds A `GRanges` of fragment ends.
#' @param genome A resolved genome.
#' @param k Length of the 3'-terminal k-mer.
#' @param maxHits Highest number of genome matches for a k-mer to be unique.
#' @param distanceReading,distanceNonreading See [designPrimers()].
#' @param chromosomes Names of the sequences to search, or `NULL` for all
#'     without an underscore.
#' @return `fragEnds` with the masked `fe_sequence`.
#' @noRd
.maskNonUnique <- function(fragEnds, genome, k, maxHits, distanceReading,
    distanceNonreading, chromosomes) {
    seqs <- toupper(fragEnds$fe_sequence)
    w <- nchar(seqs)
    re1Left <- fragEnds$RE1_side == "left"
    leftWin <- ifelse(re1Left, distanceReading, distanceNonreading)
    rightWin <- ifelse(re1Left, distanceNonreading, distanceReading)
    cand <- do.call(rbind, lapply(seq_along(seqs), function(i) {
        plus <- seq.int(max(k, w[i] - rightWin[i] + k), w[i])
        minus <- seq.int(1, max(0, min(leftWin[i], w[i]) - k + 1))
        data.frame(i = i, pos = c(plus, minus),
            kmer = c(substring(seqs[i], plus - k + 1, plus),
                .revComp(substring(seqs[i], minus, minus + k - 1))))
    }))
    cand <- cand[!grepl("[^ACGT]", cand$kmer), ]
    if (is.null(chromosomes)) {
        all <- names(.genomeSeqlengths(genome))
        chromosomes <- all[!grepl("_", all)]
        if (length(chromosomes) == 0) chromosomes <- all
    }
    hits <- .countGenomeHits(unique(cand$kmer), genome, chromosomes)
    bad <- cand[hits[cand$kmer] > maxHits, ]
    for (i in unique(bad$i)) {
        ch <- strsplit(seqs[i], "")[[1]]
        p <- bad$pos[bad$i == i]
        ch[p] <- tolower(ch[p])
        seqs[i] <- paste(ch, collapse = "")
    }
    fragEnds$fe_sequence <- seqs
    fragEnds
}

#' Uniqueness steps of design4CPrimers()
#'
#' Counts genome matches, redesigns fragment ends without a unique pair, and
#' drops non-unique pairs if asked.
#' @param primers A primer table from [designPrimers()].
#' @param fragEnds The `GRanges` of fragment ends.
#' @param genome A resolved genome.
#' @param threePrimeLength See [checkPrimerSpecificity()].
#' @param redesign Logical; run `.redesignNonUnique()`.
#' @param uniqueOnly Logical; drop non-unique primer pairs.
#' @param distanceReading,distanceNonreading See [designPrimers()].
#' @param design Function passed to `.redesignNonUnique()`.
#' @param verbose Logical; print progress messages.
#' @return The primer table with the uniqueness columns.
#' @noRd
.uniqueness <- function(primers, fragEnds, genome, threePrimeLength,
    redesign, uniqueOnly, distanceReading, distanceNonreading, design,
    verbose) {
    primers <- .specificity(primers, genome, threePrimeLength,
        verbose = verbose)
    if (redesign)
        primers <- .redesignNonUnique(primers, fragEnds, genome,
            threePrimeLength, 1, distanceReading, distanceNonreading, NULL,
            design, verbose)
    if (uniqueOnly)
        primers <- .dropRownames(primers[primers$primer_pair_unique, ,
            drop = FALSE])
    primers
}
