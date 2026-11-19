### SLIM SINGLE-CELL DATA FOR THE phase_time VIGNETTE AND EXAMPLES

## Writes data/jackson20_ypd.rda: 2000 cells of Jackson et al. 2020,
## YPD (GEO GSE125162), with the counts of only the genes of the cohorts
## the vignette uses: the five Cyclebase peak-time bins (the phase), the
## five Spellman et al. 1998 cohorts (the landmarks) and the daughter
## genes. `total` is each cell's total count over all genes.
## Input: the light extract of the owner's pseudophase pipeline
## (genomeBrowser data/yeast/clusterTranscriptomes_pseudophase.R ->
## DATA_pseudophase.rda -> teaching pwm/scmw_extract.R -> jackson20.rda).
## Not part of the package build (.Rbuildignore). Run from the package
## root: Rscript data-raw/jackson20_ypd.R [jackson20.rda]

suppressPackageStartupMessages(library(Matrix))

args <- commandArgs(trailingOnly=TRUE)
infile <- if ( length(args) ) args[1] else
    "~/work/teaching/pwm/scmw/jackson20.rda"
e <- new.env()
load(infile, e)
x <- e$J$jackson20_YPD
rm(e)

phase <- paste0("cdc_bins_", 1:5)
marks <- paste0("sp_", c("M/G1", "G1", "S", "G2", "M"))
cohorts <- x$cohorts[c(phase, marks, "daughter")]
genes <- intersect(unique(unlist(cohorts)), rownames(x$counts))
cohorts <- lapply(cohorts, intersect, genes)

set.seed(1)
cells <- sort(sample(ncol(x$counts), 2000))

counts <- x$counts[genes, cells]
storage.mode(counts@x) <- "double"
jackson20_ypd <- list(counts=counts,
                      total=x$total[cells],
                      cohorts=cohorts,
                      mu=x$mu)
save(jackson20_ypd, file="data/jackson20_ypd.rda", compress="xz")
cat("genes", nrow(counts), "cells", ncol(counts), "size",
    file.size("data/jackson20_ypd.rda"), "\n")
print(sapply(cohorts, length))
