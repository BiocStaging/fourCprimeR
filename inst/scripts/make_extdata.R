## How the files in inst/extdata were made.
##
## EPOR_locus.fa.gz   120 kb of human chr19 around EPOR (hg38,
##                    chr19:11,325,001-11,445,000), taken from
##                    BSgenome.Hsapiens.UCSC.hg38 and named "EPOR_locus".
## example_ROIs.txt   two regions of interest in that sequence, written by
##                    hand: the EPOR promoter and the EPOR 3' end.
## example_result.rds the result of design4CPrimers() on these files with
##                    default settings (Primer3 2.6.1), loaded by the vignette
##                    when primer3_core is not installed.
## primer3_settings.txt  the default Primer3 settings; see its header.
##
## Run from the package source directory: Rscript inst/scripts/make_extdata.R
suppressPackageStartupMessages({
    library(Biostrings)
    library(BSgenome.Hsapiens.UCSC.hg38)
    library(fourCprimeR)
})
ext <- file.path("inst", "extdata")

locus <- DNAStringSet(BSgenome.Hsapiens.UCSC.hg38$chr19[11325001:11445000])
names(locus) <- "EPOR_locus"
writeXStringSet(locus, file.path(ext, "EPOR_locus.fa.gz"), compress = TRUE)

writeLines(c("EPOR_promoter\tEPOR_locus:59,150-59,450",
    "EPOR_3prime\tEPOR_locus:52,050-52,350"),
    file.path(ext, "example_ROIs.txt"))

stopifnot(nzchar(findPrimer3()))
res <- design4CPrimers(file.path(ext, "example_ROIs.txt"),
    file.path(ext, "EPOR_locus.fa.gz"), distanceReading = 35,
    distanceNonreading = 50, tmRange = c(50, 55, 65), checkSpecificity = TRUE,
    verbose = FALSE)
saveRDS(res, file.path(ext, "example_result.rds"))
