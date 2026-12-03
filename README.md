# fourCprimeR

Design reading and non-reading inverse-PCR primers for 4C-seq, and choose a
pair of restriction enzymes that works for several viewpoints at once, so they
can all be profiled from a single 4C template.

## Installation

```r
BiocManager::install("fourCprimeR")
```

The development version from GitHub:

```r
BiocManager::install("drierlab/fourCprimeR")
```

Primer3 (>= 2.5.0) must be installed so that `primer3_core` is on the `PATH`
(e.g. `brew install primer3`, `conda install -c bioconda primer3` or
`apt install primer3`).

## Usage

```r
library(fourCprimeR)
res <- design4CPrimers("rois.txt", "hg38")
writeResults(res, "my4C")   # RDS, BED files and primer ordering files
```

`my4C_primers_to_order.txt` explains exactly which oligos to order;
`my4C_primers_to_order.tsv` is an order sheet. See
`vignette("fourCprimeR")` for details.

A command-line script, `inst/scripts/run_fourCprimeR.R`, takes the same
settings as options (`Rscript run_fourCprimeR.R --help`).

## Web app

[`web_app/`](web_app) is a Shiny front end that runs the same design in a
browser, without installing R. It is distributed as a Docker image for
Intel/AMD and ARM computers:

```bash
docker run -d --name fourcprimer -p 7860:7860 -v fourcprimer-genomes:/genomes ghcr.io/drierlab/fourcprimer-web:latest
```

then open <http://localhost:7860>. Double-click start scripts for Windows
and macOS, the genome builds offered and server deployment are described in
[`web_app/README.md`](web_app/README.md).

## Repository layout

The R package is at the repository root (as Bioconductor requires). The
web app is in `web_app/` and the workflow that builds its image is in
`.github/workflows/`; both are excluded from the package build.
