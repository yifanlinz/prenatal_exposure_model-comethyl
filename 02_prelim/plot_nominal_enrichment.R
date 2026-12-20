#!/usr/bin/env Rscript
# Plot nominal enrichment tables for modules missing *_nominal_Plot.png.
# Does not re-run GREAT — uses existing *_Module_Enrichment_nominal.txt.
#
#   COMETHYL_PLOT_RUN=run_minSize100_deepSplit2 \
#     Rscript 02_prelim/plot_nominal_enrichment.R

lib <- Sys.getenv("COMETHYL_LIB", unset = "")
if (!nzchar(lib)) stop("COMETHYL_LIB is empty")
.libPaths(c(lib, .libPaths()))

suppressPackageStartupMessages({
    library(comethyl)
})

results_root <- Sys.getenv(
    "COMETHYL_OUT",
    unset = "/home/yfzlin/prenatal_exposure_model-comethyl/work/02_prelim/results"
)
run_name <- Sys.getenv("COMETHYL_PLOT_RUN", unset = "run_minSize100_deepSplit2")
run_dir <- file.path(results_root, run_name)
if (!dir.exists(run_dir)) stop("Missing run dir: ", run_dir)
setwd(run_dir)
message("[nom-plot] ", run_dir)

ensure_png <- function(pdf_file, dpi = 150) {
    if (!file.exists(pdf_file)) return(invisible(NULL))
    pdftoppm <- Sys.which("pdftoppm")
    if (!nzchar(pdftoppm)) return(invisible(NULL))
    stem <- sub("\\.pdf$", "", pdf_file)
    stem_base <- basename(stem)
    status <- system2(pdftoppm, c("-png", "-r", as.character(dpi), pdf_file, stem))
    re <- paste0("^", gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", stem_base),
                 "-[0-9]+\\.png$")
    pages <- list.files(dirname(pdf_file), pattern = re, full.names = TRUE)
    if (length(pages) == 1L) file.rename(pages, paste0(stem, ".png"))
    pngs <- list.files(
        dirname(pdf_file),
        pattern = paste0("^", gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", stem_base),
                         "(-[0-9]+)?\\.png$"),
        full.names = TRUE
    )
    if (length(pngs)) unlink(pdf_file)
    invisible(status)
}

noms <- list.files(pattern = "_Module_Enrichment_nominal\\.txt$")
for (nf in noms) {
    mod <- sub("_Module_Enrichment_nominal\\.txt$", "", nf)
    out_pdf <- paste0(mod, "_Module_Enrichment_nominal_Plot.pdf")
    out_png <- paste0(mod, "_Module_Enrichment_nominal_Plot.png")
    if (file.exists(out_png)) {
        if (file.exists(out_pdf)) unlink(out_pdf)
        message("[nom-plot] keep ", out_png)
        next
    }
    tab <- utils::read.delim(nf, check.names = FALSE)
    if (!nrow(tab)) {
        message("[nom-plot] empty nominal table for ", mod, "; skip")
        next
    }
    if (!"log_p" %in% names(tab)) {
        tab$log_p <- -log10(pmax(tab$p, .Machine$double.xmin))
    }
    message("[nom-plot] ", mod, " (", nrow(tab), " nominal terms)")
    plotEnrichment(tab, nTerms = 15, file = out_pdf)
    ensure_png(out_pdf)
}

message("[nom-plot] Done")
