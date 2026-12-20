#!/usr/bin/env Rscript
# Heatmap of ME–trait bicor for EVERY module with any nominal p < cutoff
# vs Sex_M / Treatment traits (not a "top N" subset).
#
# Writes in the run folder (or COMETHYL_OUT if already set to the run):
#   Significant_Module_Associations.txt
#   Sig_Modules_ME_Trait_Heatmap.pdf/.png
#
#   COMETHYL_PLOT_RUN=run_covMin15_methSD075_minSize100_deepSplit2 \
#     Rscript 02_prelim/plot_sig_me_trait_heatmap.R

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
run_name <- Sys.getenv("COMETHYL_PLOT_RUN", unset = "")
run_dir <- if (nzchar(run_name)) {
    file.path(results_root, run_name)
} else {
    results_root
}
# If COMETHYL_OUT already points at the run folder, use it directly
if (file.exists(file.path(results_root, "ME_Trait_Correlation_Stats.txt")) &&
    !file.exists(file.path(run_dir, "ME_Trait_Correlation_Stats.txt"))) {
    run_dir <- results_root
}
p_cut <- as.numeric(Sys.getenv("COMETHYL_SIG_P", unset = "0.05"))

if (!dir.exists(run_dir)) stop("Missing run dir: ", run_dir)
setwd(run_dir)
message("[sig-heat] ", run_dir, "  p < ", p_cut)

stats_file <- "ME_Trait_Correlation_Stats.txt"
if (!file.exists(stats_file)) stop("Missing ", stats_file)
MEtraitCor <- utils::read.delim(stats_file, check.names = FALSE)

trait_keep <- c(
    "Sex_M", "Treatment", "Treatment_WF", "Treatment_HDM", "Treatment_WFHDM"
)
sig <- MEtraitCor[
    MEtraitCor$module != "grey" &
        MEtraitCor$trait %in% trait_keep &
        !is.na(MEtraitCor$p) &
        MEtraitCor$p < p_cut,
    ,
    drop = FALSE
]
if (!nrow(sig)) stop("No significant module–trait hits at p < ", p_cut)
sig <- sig[order(sig$p, sig$module, sig$trait), , drop = FALSE]
utils::write.table(
    sig, file = "Significant_Module_Associations.txt",
    sep = "\t", quote = FALSE, row.names = FALSE
)
sig_mods <- unique(as.character(sig$module))
message("[sig-heat] ", length(sig_mods), " modules: ",
        paste(sig_mods, collapse = ", "))

# All trait rows for those modules (full trait panel, not only sig cells)
heat <- MEtraitCor[
    as.character(MEtraitCor$module) %in% sig_mods &
        MEtraitCor$module != "grey",
    ,
    drop = FALSE
]
# Stable module order by min p among sex/treatment traits
min_p <- tapply(sig$p, sig$module, min)
mod_order <- names(sort(min_p))
# Keep only traits that appear in colData / stats
traits <- unique(as.character(heat$trait))

ensure_png <- function(pdf_file, dpi = 150) {
    if (!file.exists(pdf_file)) return(invisible(NULL))
    pdftoppm <- Sys.which("pdftoppm")
    if (!nzchar(pdftoppm)) return(invisible(NULL))
    stem <- sub("\\.pdf$", "", pdf_file)
    status <- system2(pdftoppm, c("-png", "-r", as.character(dpi), pdf_file, stem))
    pages <- list.files(
        dirname(pdf_file),
        pattern = paste0("^", basename(stem), "-[0-9]+\\.png$"),
        full.names = TRUE
    )
    if (length(pages) == 1L) file.rename(pages, paste0(stem, ".png"))
    png <- paste0(stem, ".png")
    if (file.exists(png) && file.exists(pdf_file)) unlink(pdf_file)
    invisible(status)
}

out <- "Sig_Modules_ME_Trait_Heatmap.pdf"
# plotMEtraitCor expects moduleOrder as character module names present in table
plotMEtraitCor(
    heat,
    moduleOrder = mod_order,
    traitOrder = intersect(
        c("Sex_M", "Treatment", "Treatment_WF", "Treatment_HDM", "Treatment_WFHDM"),
        traits
    ),
    file = out
)
ensure_png(out)
message("[sig-heat] Wrote Significant_Module_Associations.txt and ",
        "Sig_Modules_ME_Trait_Heatmap.png")
