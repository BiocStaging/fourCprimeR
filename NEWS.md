# fourCprimeR 0.99.4

Changes in response to the Bioconductor review:

* Loading the package with `library()` shows a message if Primer3 is not
  found, with a link to the installation instructions.
* The README and `?designPrimers` cite Primer3 and state that the default
  Primer3 settings are derived from a settings file in the Primer3 source.

# fourCprimeR 0.99.3

* Rewrapped a vignette line longer than 80 characters (BiocCheck NOTE).

# fourCprimeR 0.99.2

* New `inst/CITATION`: cite the bioRxiv preprint
  (doi:10.64898/2026.12.11.773467); the README and vignette say so.

# fourCprimeR 0.99.1

Changes in response to the Bioconductor review:

* A failing Primer3 run now stops with an error that gives Primer3's exit
  status and its messages, instead of being ignored. Problems with single
  fragment ends are still reported as warnings.
* `findPrimer3()` and `designPrimers()` warn if the Primer3 found is older
  than 2.5.0 or its version cannot be determined.
* `makeEnzymePairs()` rejects recognition sites that are not palindromic,
  because fragment ends are searched on the plus strand only. All enzymes in
  `knownEnzymes()`, and degenerate palindromes such as GANTC, are accepted.
* New top-level `INSTALL` file with Primer3 installation instructions for
  Linux, macOS and Windows.
* `inst/extdata/primer3_settings.txt`: its comments, which came from the
  example settings file `p3_th_settings.txt` in the Primer3 source, are
  replaced by new ones that state its origin. The parameter values are
  unchanged, so designs are identical.
* Vignette: compares fourCprimeR with existing tools for 4C-seq primer
  design.
* Internal functions are documented with roxygen (`@noRd`).
* New tests for Primer3 failures and versions, non-palindromic sites, ROI
  and genome input, and the uniqueness steps.

# fourCprimeR 0.99.0

* Initial Bioconductor submission.
* Designs reading and non-reading 4C-seq primers with Primer3 for several
  viewpoints and candidate restriction enzyme pairs.
* Primer3 defaults follow Krijger et al. (2020) for Tm (50/55/65 C) and
  Splinter et al. (2012) for GC (30-70%) and mononucleotide runs (<= 4 nt),
  with a maximum hairpin Tm of 40 C; all are in
  `inst/extdata/primer3_settings.txt` and can be replaced with `settingsFile`.
* Primer3 designs on each fragment end as the 4C circle joins it (the
  RE2-end part, a spacer, then the RE1-end part), so the two outward primers
  form an ordinary Primer3 pair and every Primer3 check (hairpin, self- and
  pair dimers, 3' end stability) is made on the oligos that are ordered,
  as in 4Cpd. Earlier development versions designed inward primers and
  reverse-complemented them, so those checks were made on the complementary
  sequences.
* `makeEnzymePairs()` accepts enzyme names (`knownEnzymes()`: DpnII, MboI,
  Sau3AI, Csp6I, CviQI, NlaIII, BfaI, MseI, MluCI, HindIII, EcoRI, BglII,
  BamHI, XbaI) as well as recognition sequences, and names a pair after its
  two cutters when `name` is omitted. The command-line script and the web app
  take names too.
  An enzyme-pair table passed to `design4CPrimers()` or `--enzyme_pairs`
  may leave out the `name` column. Tests cover all 14 enzymes and manual
  sites in the package, the command-line script and the web app.
* `prepareROIs()` stops with a clear error when a data.frame lacks the
  `ROI_name` or `coordinates` column, or holds no ROIs, instead of returning
  no ROIs.
* ROI files can be BED files (`chr`, `start`, `end`, optional `name`; 0-based
  start), detected automatically by `readROIs()`, `prepareROIs()` and the
  command-line script.
* `readingPrimerAtRE1` (`"prefer"`, `"force"`, `"free"`) controls whether
  the reading primer must end with the RE1 site; the default prefers it and
  falls back to the 35 bp window.
* `checkSpecificity = TRUE` (command line: `--check_specificity`) counts
  genome-wide exact matches of every primer's 3'-end 18 nt and ranks pairs
  that are not unique last. It is off by default because it scans the
  whole genome.
* With the check on, fragment ends where every primer pair includes a primer that is not
  unique in the genome are redesigned once with every non-unique 3' end
  excluded (Primer3 lower-case masking), and the unique pairs found are
  added (`redesignNonUnique`, default `TRUE`).
* Chooses the enzyme pair that serves the most viewpoints and writes primer
  ordering instructions and an order sheet. The primers to order also cover
  the next-best enzyme pair, as a second template (`nEnzymePairs`,
  default 2).
