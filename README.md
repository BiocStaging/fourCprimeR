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
browser, without installing R. It runs in Docker on Windows, macOS and
Linux (Intel/AMD and ARM):

1. Install and start [Docker Desktop](https://www.docker.com/products/docker-desktop/).
2. Download this repository (**Code** → **Download ZIP**) and unzip it.
3. In the `web_app` folder, double-click `run_fourcprimer.cmd` (Windows)
   or `run_fourcprimer.command` (macOS), or run `./run_fourcprimer.sh`
   (Linux). The app opens in your browser at <http://localhost:7860>.
4. Choose a genome build and click its **Download** button the first
   time; genomes are kept between runs.

If the app image cannot be downloaded, build it yourself with
`web_app/build_image.cmd` (Windows) or `bash web_app/build_image.sh`.
Step-by-step instructions, stopping and updating the app, and server
deployment (Hugging Face, ShinyProxy) are in
[`web_app/README.md`](web_app/README.md#quick-start-run-the-app-on-your-computer).

## Repository layout

The R package is at the repository root (as Bioconductor requires). The
web app is in `web_app/` and the workflow that builds its image is in
`.github/workflows/`; both are excluded from the package build.

## Authors

- Ameen Haj-Yahia ([GitHub](https://github.com/ameenhy),
  [ORCID 0009-0008-6715-6997](https://orcid.org/0009-0008-6715-6997))
- Yotam Drier, maintainer
  ([ORCID 0000-0003-1725-2995](https://orcid.org/0000-0003-1725-2995))
