#' Single-cell counts of budding yeast in YPD, cohort genes only.
#'
#' 2000 cells, drawn at random (seed 1) from the 11037 cells of
#' Jackson et al. 2020 in rich medium (YPD; GEO GSE125162), with the
#' counts of only the 3162 genes of the cohorts used for the
#' division-cycle phase in \code{vignette("phase_time")}: five
#' peak-time bins of the genes that Cyclebase 3.0 (PMID 25378319) calls
#' periodic (p < 0.05), five cohorts of Spellman et al. 1998, and seven
#' genes expressed in daughter cells. A random sample of an
#' asynchronous population keeps its age distribution, so ERA applies
#' to it as to the whole. Made by \code{data-raw/jackson20_ypd.R} (in
#' the source repository) from the owner's pseudophase pipeline.
#' @format A list:
#' \describe{
#'   \item{counts}{sparse matrix (\code{Matrix::dgCMatrix}), genes x
#'     cells, with yeast systematic gene IDs as row names.}
#'   \item{total}{total counts per cell over all genes.}
#'   \item{cohorts}{named list of gene IDs: \code{cdc_bins_1} to
#'     \code{cdc_bins_5} (Cyclebase peak-time bins, in cycle order),
#'     \code{sp_M/G1}, \code{sp_G1}, \code{sp_S}, \code{sp_G2},
#'     \code{sp_M} (Spellman et al. 1998) and \code{daughter}.}
#'   \item{mu}{growth rate of the culture, natural log per hour; the
#'     doubling time is \code{log(2)/mu}.}
#' }
#' @source Jackson CA, Castro DM, Saldi GA, Bonneau R, Gresham D (2020).
#'     Gene regulatory network reconstruction using single-cell RNA
#'     sequencing of barcoded genotypes in diverse environments. eLife
#'     9. \doi{10.7554/eLife.51254}
#' @references Spellman PT, Sherlock G, Zhang MQ, Iyer VR, Anders K,
#'     Eisen MB, Brown PO, Botstein D, Futcher B (1998). Comprehensive
#'     identification of cell cycle-regulated genes of the yeast
#'     Saccharomyces cerevisiae by microarray hybridization. Mol Biol
#'     Cell 9:3273-3297. \doi{10.1091/mbc.9.12.3273}
#' @usage data(jackson20_ypd)
#' @keywords datasets
"jackson20_ypd"
