#!/usr/bin/env Rscript
# Extra figures for scenario A (deepSplit=1, minModuleSize=100):
#   1) Sample_ME / Sample_Correlation heatmaps with samples ordered by treatment
#   2) Blue-module follow-ups (same trio as turquoise)

suppressPackageStartupMessages({
    library(comethyl)
    library(ggplot2)
    library(reshape2)
    library(scales)
})

lib <- Sys.getenv("COMETHYL_LIB", unset = "")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))

results_root <- Sys.getenv(
    "COMETHYL_OUT",
    unset = "/home/yfzlin/prenatal_exposure_model-comethyl/work/02_prelim/results"
)
a_dir <- file.path(results_root, "run_minSize100_deepSplit1")
sample_info_path <- Sys.getenv(
    "COMETHYL_SAMPLE_INFO",
    unset = "/home/yfzlin/prenatal_exposure_model-comethyl/02_prelim/sample_info.csv"
)

stopifnot(dir.exists(a_dir))
stopifnot(file.exists(file.path(a_dir, "Modules.rds")))
stopifnot(file.exists(file.path(results_root, "Region_Methylation.rds")))
stopifnot(file.exists(sample_info_path))

setwd(a_dir)
message("[A-extras] Working in ", a_dir)

modules <- readRDS("Modules.rds")
meth <- readRDS(file.path(results_root, "Region_Methylation.rds"))
sample_meta <- utils::read.csv(sample_info_path, check.names = FALSE,
                               stringsAsFactors = FALSE)

tx_levels <- c("PBS", "WF", "HDM", "WFHDM")
sample_meta$Treatment <- factor(sample_meta$Treatment, levels = tx_levels)
# Order: PBS1..PBS5, WF1.., HDM1.., WFHDM1.. (by Annot_treatment within Treatment)
sample_meta <- sample_meta[order(sample_meta$Treatment,
                                 sample_meta$Replicate_id,
                                 sample_meta$Annot_treatment), ]
sample_meta$Label <- as.character(sample_meta$Label)

# Map CpG-report filenames (ME rownames) -> Label
report_pattern <- "CpG_report\\.txt\\.gz"
report_files <- list.files(
    Sys.getenv("COMETHYL_DATA",
               unset = "/quobyte/hgjigrp/Yifan/EMSeq_cytosine_reports"),
    pattern = report_pattern
)
match_report <- function(sample_id) {
    hits <- report_files[startsWith(report_files, paste0(sample_id, "_"))]
    if (length(hits) != 1L) {
        stop("Expected one report for ", sample_id, "; found ", length(hits))
    }
    hits
}
sample_meta$filename <- vapply(sample_meta$Sample_id, match_report, character(1))

MEs <- modules$MEs
# Align ME rows to treatment order
ord_files <- sample_meta$filename
missing <- setdiff(ord_files, rownames(MEs))
if (length(missing)) stop("ME rownames missing: ", paste(missing, collapse = ", "))
MEs_ord <- MEs[ord_files, , drop = FALSE]
rownames(MEs_ord) <- sample_meta$Label

# Drop grey ME column for the sample×module heatmap (matches typical WGCNA view)
me_cols <- setdiff(colnames(MEs_ord), "grey")
# Keep module dendrogram column order when available
moduleDendro <- readRDS("Module_ME_Dendrogram.rds")
mod_order <- moduleDendro$labels[moduleDendro$order]
mod_order <- intersect(mod_order, me_cols)
mod_order <- c(mod_order, setdiff(me_cols, mod_order))
MEs_plot <- MEs_ord[, mod_order, drop = FALSE]

colData <- data.frame(
    Sex_M = as.integer(sample_meta$Sex == "M"),
    Treatment_WF = as.integer(sample_meta$Treatment == "WF"),
    Treatment_HDM = as.integer(sample_meta$Treatment == "HDM"),
    Treatment_WFHDM = as.integer(sample_meta$Treatment == "WFHDM"),
    Treatment = as.numeric(sample_meta$Treatment) - 1,
    row.names = sample_meta$filename,
    check.names = FALSE
)
# Align colData to original ME rownames for plot functions that index by filename
colData <- colData[rownames(MEs), , drop = FALSE]

ensure_png <- function(pdf_file, dpi = 150) {
    if (grepl("Run_Summary\\.pdf$", pdf_file)) return(invisible(NULL))
    if (!grepl("\\.pdf$", pdf_file, ignore.case = TRUE) || !file.exists(pdf_file)) {
        return(invisible(NULL))
    }
    pdftoppm <- Sys.which("pdftoppm")
    if (!nzchar(pdftoppm)) return(invisible(NULL))
    stem <- sub("\\.pdf$", "", pdf_file)
    stem_base <- basename(stem)
    stem_re <- gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", stem_base)
    dir <- dirname(pdf_file)
    if (!nzchar(dir)) dir <- "."
    pngs <- list.files(dir, pattern = paste0("^", stem_re, "(-[0-9]+)?\\.png$"),
                       full.names = TRUE)
    if (length(pngs) && all(file.info(pngs)$mtime >= file.info(pdf_file)$mtime)) {
        unlink(pdf_file)
        return(invisible(pngs))
    }
    status <- system2(pdftoppm, c("-png", "-r", as.character(dpi), pdf_file, stem))
    pages <- list.files(dir, pattern = paste0("^", stem_re, "-[0-9]+\\.png$"),
                        full.names = TRUE)
    if (length(pages) == 1L) file.rename(pages, paste0(stem, ".png"))
    if (length(list.files(dir, pattern = paste0("^", stem_re, "(-[0-9]+)?\\.png$")))) {
        unlink(pdf_file)
    }
    invisible(status)
}

# ---- (1) Treatment-ordered heatmaps ----------------------------------------

hm_colors <- WGCNA::blueWhiteRed(100, gamma = 0.3)

plot_ordered_heatmap <- function(mat, file, legend_title, mid_zero = TRUE) {
    # mat: rows = samples (already treatment-ordered), cols = variables
    df <- reshape2::melt(as.matrix(mat), varnames = c("sample", "variable"),
                         value.name = "value")
    df$sample <- factor(df$sample, levels = rev(rownames(mat)))
    df$variable <- factor(df$variable, levels = colnames(mat))

    lim <- if (mid_zero) max(abs(df$value), na.rm = TRUE) else NULL
    p <- ggplot(df, aes(x = variable, y = sample, fill = value)) +
        geom_tile(color = NA) +
        { if (mid_zero) {
            scale_fill_gradientn(colours = hm_colors, limits = c(-lim, lim),
                                 name = legend_title)
          } else {
            scale_fill_gradientn(colours = hm_colors, name = legend_title)
          }
        } +
        scale_x_discrete(expand = c(0, 0), position = "top") +
        scale_y_discrete(expand = c(0, 0)) +
        labs(x = NULL, y = NULL,
             title = "Samples ordered by treatment (PBS -> WF -> HDM -> WFHDM)") +
        theme_bw(base_size = 12) +
        theme(
            axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0,
                                       size = 9, color = "black"),
            axis.text.y = element_text(size = 9, color = "black"),
            axis.ticks = element_blank(),
            panel.grid = element_blank(),
            panel.border = element_rect(color = "black", linewidth = 0.8),
            legend.position = "right",
            plot.title = element_text(size = 11)
        )
    out <- if (grepl("\\.pdf$", file, ignore.case = TRUE)) {
        sub("\\.pdf$", ".png", file, ignore.case = TRUE)
    } else {
        file
    }
    ggsave(out, p, width = 10, height = 8.5, dpi = 150)
    message("[A-extras] Wrote ", basename(out))
}

# Sample × ME heatmap (treatment order on rows; module dendro order on cols)
plot_ordered_heatmap(
    MEs_plot,
    file = "Sample_ME_Heatmap_by_Treatment.pdf",
    legend_title = "Module\nEigennode",
    mid_zero = TRUE
)

# Sample correlation heatmap (both axes treatment-ordered)
sampleCor <- getCor(MEs_ord, transpose = TRUE, corType = "bicor")
sampleCor <- sampleCor[rownames(MEs_ord), rownames(MEs_ord), drop = FALSE]
plot_ordered_heatmap(
    sampleCor,
    file = "Sample_Correlation_Heatmap_by_Treatment.pdf",
    legend_title = "Bicor",
    mid_zero = TRUE
)

# ---- (2) Blue module follow-ups (mirror turquoise) --------------------------

tx_trait <- "Treatment"
trait_code <- setNames(seq_along(tx_levels) - 1L, tx_levels)
tx_colors <- c(
    PBS = "#4C78A8",
    WF = "#F58518",
    HDM = "#54A24B",
    WFHDM = "#E45756"
)

if (!"blue" %in% colnames(MEs)) stop("blue module not found in scenario A MEs")
regions <- modules$regions

message("[A-extras] Blue module follow-up plots")
plotMEtraitDot(
    MEs[["blue"]],
    trait = colData[[tx_trait]],
    traitCode = trait_code,
    colors = tx_colors,
    xlab = "Treatment",
    ylab = "blue Module Eigennode",
    file = "blue_ME_Treatment_Dotplot.pdf"
)
ensure_png("blue_ME_Treatment_Dotplot.pdf")

plotMethTrait(
    "blue",
    regions = regions,
    meth = meth,
    trait = colData[[tx_trait]],
    traitCode = trait_code,
    traitColors = tx_colors,
    trait.legend.title = "Treatment",
    file = "blue_Module_Methylation_Treatment_Heatmap.pdf"
)
ensure_png("blue_Module_Methylation_Treatment_Heatmap.pdf")

if ("Sex_M" %in% colnames(colData)) {
    plotMEtraitScatter(
        MEs[["blue"]],
        trait = colData$Sex_M,
        xlab = "Sex_M",
        ylab = "blue Module Eigennode",
        file = "blue_ME_Sex_M_Scatterplot.pdf"
    )
    ensure_png("blue_ME_Sex_M_Scatterplot.pdf")
}

# Additional ME vs vs-PBS indicators
plotMEtraitScatter(
    MEs[["blue"]],
    trait = colData$Treatment_WF,
    xlab = "Treatment_WF (0=not WF, 1=WF)",
    ylab = "blue Module Eigennode",
    file = "blue_ME_Treatment_WF_Scatterplot.pdf"
)
ensure_png("blue_ME_Treatment_WF_Scatterplot.pdf")

plotMEtraitScatter(
    MEs[["turquoise"]],
    trait = colData$Treatment_HDM,
    xlab = "Treatment_HDM (0=not HDM, 1=HDM)",
    ylab = "turquoise Module Eigennode",
    file = "turquoise_ME_Treatment_HDM_Scatterplot.pdf"
)
ensure_png("turquoise_ME_Treatment_HDM_Scatterplot.pdf")

message("[A-extras] Done. New files in ", a_dir)
print(basename(Sys.glob(file.path(a_dir, c(
    "Sample_*_by_Treatment.*",
    "blue_*",
    "turquoise_ME_Treatment_HDM_Scatterplot.*"
)))))
