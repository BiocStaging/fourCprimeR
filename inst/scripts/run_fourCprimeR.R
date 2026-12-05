#!/usr/bin/env Rscript
## Command-line interface to fourCprimeR.
## Example: Rscript run_fourCprimeR.R -f rois.txt -g hg38 --output_prefix my4C

if (!requireNamespace("optparse", quietly = TRUE))
    stop("this script needs the 'optparse' package")
suppressPackageStartupMessages(library(fourCprimeR))
library(optparse)

opts <- list(
    make_option(c("-f", "--file"), type = "character",
        help = "ROI file: tab-separated name, coordinates[, distance], or a BED file (chr, start, end[, name])"),
    make_option(c("-g", "--genome"), type = "character",
        help = "Genome name (hg38, hg19, mm39, mm10, mm9), BSgenome package
                name or FASTA file"),
    make_option(c("-d", "--distance_tolerated"), type = "numeric",
        default = 1000, help = "Distance to ROI tolerated [%default]"),
    make_option("--min_nonblind_frag_width", type = "numeric", default = 200,
        help = "Minimum width of non-blind fragment ends [%default]"),
    make_option("--enzyme_pairs", type = "character", default = NULL,
        help = "Tab-separated file with columns firstCutter and
                secondCutter (sites or enzyme names, see knownEnzymes()) and
                optionally name [default: defaultEnzymePairs()]"),
    make_option("--min_primer_tm", type = "numeric", default = 50,
        help = "Minimum primer Tm [%default]"),
    make_option("--opt_primer_tm", type = "numeric", default = 55,
        help = "Optimal primer Tm [%default]"),
    make_option("--max_primer_tm", type = "numeric", default = 65,
        help = "Maximum primer Tm [%default]"),
    make_option("--max_primer_tm_difference", type = "numeric", default = 5,
        help = "Maximum Tm difference within a pair [%default]"),
    make_option("--distance_reading", type = "numeric", default = 35,
        help = "Maximum distance of reading primer to RE1 [%default]"),
    make_option("--distance_nonreading", type = "numeric", default = 50,
        help = "Maximum distance of non-reading primer to RE2 [%default]"),
    make_option("--primer3_path", type = "character", default = findPrimer3(),
        help = "Path to primer3_core [%default]"),
    make_option("--reading_primer_at_RE1", type = "character",
        default = "prefer",
        help = "prefer, force or free: whether the reading primer must end
                at the RE1 site [%default]"),
    make_option("--check_specificity", action = "store_true",
        dest = "check_specificity", default = FALSE,
        help = "Check primer 3' ends for genome-wide uniqueness (off by default)"),
    make_option("--three_prime_length", type = "numeric", default = 18,
        help = "3'-terminal nucleotides matched in the uniqueness check [%default]"),
    make_option("--unique_only", action = "store_true", default = FALSE,
        help = "Keep only primer pairs unique in the genome"),
    make_option("--no_redesign_non_unique", action = "store_false",
        dest = "redesign_non_unique", default = TRUE,
        help = paste("Do not redesign fragment ends whose primer pairs all",
            "include a non-unique primer")),
    make_option("--order_RE_pair", type = "character", default = NULL,
        help = "Enzyme pair to use in the ordering file [automatic]"),
    make_option("--n_enzyme_pairs_to_order", type = "numeric", default = 2,
        help = paste("Enzyme pairs to list primers to order for: the best",
            "and the next ones, each a separate 4C template [%default]")),
    make_option("--n_backup_primer_pairs", type = "numeric", default = 2,
        help = "Backup primer pairs per ROI in the ordering file [%default]"),
    make_option("--output_prefix", type = "character",
        default = paste0("4Cseq_primers_",
            format(Sys.time(), "%Y-%m-%d_%H%M%S")),
        help = "Output file prefix [4Cseq_primers_<time>]"))
parser <- OptionParser(option_list = opts)
opt <- parse_args(parser)
if (is.null(opt$file) || is.null(opt$genome)) {
    print_help(parser)
    stop("--file and --genome are required", call. = FALSE)
}

pairs <- defaultEnzymePairs()
if (!is.null(opt$enzyme_pairs))
    pairs <- read.delim(opt$enzyme_pairs, stringsAsFactors = FALSE)

res <- design4CPrimers(opt$file, opt$genome, enzymePairs = pairs,
    distanceTolerated = opt$distance_tolerated,
    minFragWidth = opt$min_nonblind_frag_width,
    distanceReading = opt$distance_reading,
    distanceNonreading = opt$distance_nonreading,
    tmRange = c(opt$min_primer_tm, opt$opt_primer_tm, opt$max_primer_tm),
    maxTmDifference = opt$max_primer_tm_difference,
    primer3 = opt$primer3_path,
    readingPrimerAtRE1 = opt$reading_primer_at_RE1,
    checkSpecificity = opt$check_specificity,
    threePrimeLength = opt$three_prime_length,
    uniqueOnly = opt$unique_only,
    redesignNonUnique = opt$redesign_non_unique)
if (nrow(res$primers) == 0)
    stop("no primers were found for any ROI", call. = FALSE)
files <- writeResults(res, opt$output_prefix, enzymePair = opt$order_RE_pair,
    nBackup = opt$n_backup_primer_pairs,
    nEnzymePairs = opt$n_enzyme_pairs_to_order)
message("Files written:\n", paste0("  ", files, collapse = "\n"))
