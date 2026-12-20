#!/usr/bin/env Rscript
# CpG-cluster comethylation analysis for the prenatal-exposure mouse EMSeq
# cohort.
#
# Adapted from 01_example-data-run/run_cpg_cluster_example.R (GSE140730 /
# comethyl vignette), with these changes:
#   1. Sample table is 02_prelim/sample_info.csv (not GEO traits / xlsx).
#   2. CpG reports live under COMETHYL_DATA (Yifan EMSeq cytosine reports).
#   3. getCpGs() uses mouse chromosomes; annotation/enrichment use mm10.
#   4. Categorical traits are encoded as numeric columns for comethyl.
#   5. Follow-up plots target Treatment instead of Diagnosis_ASD.

lib <- Sys.getenv("COMETHYL_LIB", unset = "")
if (!nzchar(lib)) {
    stop("COMETHYL_LIB is empty. Launch this script from run_prelim.sh.")
}
.libPaths(c(lib, .libPaths()))

suppressPackageStartupMessages({
    library(comethyl)
    library(tidyverse)
})

data_dir <- Sys.getenv("COMETHYL_DATA")
out_dir <- Sys.getenv("COMETHYL_OUT")
sample_info_path <- Sys.getenv("COMETHYL_SAMPLE_INFO")
genome <- Sys.getenv("COMETHYL_GENOME", unset = "mm10")
cpus <- as.integer(Sys.getenv("COMETHYL_CPUS", unset = "4"))
if (is.na(cpus) || cpus < 1L) cpus <- 1L

scripts_dir <- Sys.getenv("COMETHYL_SCRIPTS", unset = "")
if (!nzchar(scripts_dir)) {
    # Fallback when launched without config.sh: directory of this Rscript.
    file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (length(file_arg)) {
        scripts_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[[1]])))
    } else {
        scripts_dir <- getwd()
    }
}
integer_n_helper <- file.path(scripts_dir, "plot_region_stats_integer_n.R")
if (!file.exists(integer_n_helper)) {
    stop("Missing integer-n plot helper: ", integer_n_helper)
}
source(integer_n_helper)
module_panels_helper <- file.path(scripts_dir, "plot_module_panels.R")
if (!file.exists(module_panels_helper)) {
    stop("Missing module-panel helper: ", module_panels_helper)
}
source(module_panels_helper)

if (!nzchar(data_dir) || !dir.exists(data_dir)) {
    stop("COMETHYL_DATA is missing or not a directory: ", data_dir)
}
if (!nzchar(sample_info_path) || !file.exists(sample_info_path)) {
    stop("COMETHYL_SAMPLE_INFO does not exist: ", sample_info_path)
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
setwd(out_dir)
message("[prelim] Writing results to ", out_dir)
message("[prelim] CpG reports: ", data_dir)
message("[prelim] Sample info: ", sample_info_path)
message("[prelim] Genome: ", genome)

if (requireNamespace("AnnotationHub", quietly = TRUE)) {
    cache <- file.path(Sys.getenv("XDG_CACHE_HOME", unset = tempdir()),
                       "R", "AnnotationHub")
    dir.create(cache, recursive = TRUE, showWarnings = FALSE)
    AnnotationHub::setAnnotationHubOption("CACHE", value = cache)
}

options(stringsAsFactors = FALSE)
Sys.setenv(R_THREADS = 1)
WGCNA::disableWGCNAThreads()

read_table <- function(path) {
    utils::read.delim(path, check.names = FALSE)
}

# Comethyl writes a PDF. Convert it to PNG and remove the PDF.
# One-page plots -> <stem>.png; multi-page -> <stem>-1.png, <stem>-2.png, ...
png_for <- function(pdf_file) {
    stem <- sub("\\.pdf$", "", pdf_file)
    stem_base <- basename(stem)
    stem_re <- gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", stem_base)
    dir <- dirname(pdf_file)
    if (!nzchar(dir)) dir <- "."
    list.files(
        dir,
        pattern = paste0("^", stem_re, "(-[0-9]+)?\\.png$"),
        full.names = TRUE
    )
}
plot_current <- function(pdf_file) {
    length(png_for(pdf_file)) > 0L || file.exists(pdf_file)
}
ensure_png <- function(pdf_file, dpi = 150) {
    if (grepl("Run_Summary\\.pdf$", pdf_file)) return(invisible(NULL))
    if (!file.exists(pdf_file)) {
        return(invisible(NULL))
    }
    pdftoppm <- Sys.which("pdftoppm")
    if (!nzchar(pdftoppm)) {
        message("[prelim] pdftoppm not found; skipping PNG for ",
                basename(pdf_file))
        return(invisible(NULL))
    }
    stem <- sub("\\.pdf$", "", pdf_file)
    stem_base <- basename(stem)
    stem_re <- gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", stem_base)
    pdf_mtime <- file.info(pdf_file)$mtime
    existing <- png_for(pdf_file)
    if (length(existing) && all(file.info(existing)$mtime >= pdf_mtime)) {
        unlink(pdf_file)
        return(invisible(existing))
    }
    if (length(existing)) {
        unlink(existing)
    }
    message("[prelim] Writing PNG for ", basename(pdf_file))
    status <- system2(pdftoppm,
                      c("-png", "-r", as.character(dpi), pdf_file, stem))
    if (!identical(status, 0L)) {
        message("[prelim] pdftoppm failed for ", basename(pdf_file),
                " (status ", status, ")")
        return(invisible(status))
    }
    pages <- list.files(
        dirname(pdf_file),
        pattern = paste0("^", stem_re, "-[0-9]+\\.png$"),
        full.names = TRUE
    )
    # Drop the "-1" suffix when there is only one page.
    if (length(pages) == 1L) {
        file.rename(pages, paste0(stem, ".png"))
    }
    if (length(png_for(pdf_file))) unlink(pdf_file)
    invisible(status)
}

# ---- Sample table -----------------------------------------------------------
# getCpGs() matches rownames to filenames with pmatch(), so rownames must be
# the report filename (or a unique prefix). Trait columns must be numeric.

sample_meta <- utils::read.csv(sample_info_path, check.names = FALSE,
                               stringsAsFactors = FALSE)
required_cols <- c("Sample_id", "Label", "Tissue_type", "Treatment",
                   "Annot_treatment", "Age_(days)", "Sex")
missing_cols <- setdiff(required_cols, colnames(sample_meta))
if (length(missing_cols)) {
    stop("sample_info.csv is missing: ", paste(missing_cols, collapse = ", "),
         ". Re-run load_sample_tables.R.")
}
if (anyDuplicated(sample_meta$Sample_id)) {
    stop("Duplicate Sample_id values in sample_info.csv")
}
if (anyDuplicated(sample_meta$Label)) {
    stop("Duplicate Label values in sample_info.csv")
}

report_pattern <- "CpG_report\\.txt\\.gz"
report_files <- list.files(data_dir, pattern = report_pattern)
if (!length(report_files)) {
    stop("No CpG reports matching ", report_pattern, " in ", data_dir)
}

match_report <- function(sample_id) {
    hits <- report_files[startsWith(report_files, paste0(sample_id, "_"))]
    if (length(hits) != 1L) {
        stop("Expected one CpG report for ", sample_id, "; found ",
             length(hits), ": ", paste(hits, collapse = ", "))
    }
    hits
}
sample_meta$filename <- vapply(sample_meta$Sample_id, match_report,
                               character(1))
# Plot labels: HJD200_PBS1 (Sample_id + annotation treatment/replicate).
filename_to_label <- setNames(sample_meta$Label, sample_meta$filename)
sample_label_from_filename <- function(x) {
    labs <- unname(filename_to_label[as.character(x)])
    missing <- is.na(labs)
    if (any(missing)) {
        labs[missing] <- sub("_bismark.*$", "", as.character(x)[missing])
    }
    labs
}

# PBS is the reference level for treatment indicators.
# Replicate_id is kept in sample_info.csv for labeling only — not a trait.
tx_levels <- c("PBS", "WF", "HDM", "WFHDM")
unknown_tx <- setdiff(unique(sample_meta$Treatment), tx_levels)
if (length(unknown_tx)) {
    stop("Unexpected Treatment values: ", paste(unknown_tx, collapse = ", "))
}

colData <- data.frame(
    Sex_M = as.integer(sample_meta$Sex == "M"),
    Age_days = as.numeric(sample_meta[["Age_(days)"]]),
    Treatment_WF = as.integer(sample_meta$Treatment == "WF"),
    Treatment_HDM = as.integer(sample_meta$Treatment == "HDM"),
    Treatment_WFHDM = as.integer(sample_meta$Treatment == "WFHDM"),
    Treatment = as.numeric(factor(sample_meta$Treatment, levels = tx_levels)) - 1,
    row.names = sample_meta$filename,
    check.names = FALSE
)

# Keep original labels for plotting (aligned to colData rows).
trait_labels <- data.frame(
    Label = sample_meta$Label,
    Treatment = factor(sample_meta$Treatment, levels = tx_levels),
    Annot_treatment = sample_meta$Annot_treatment,
    Sex = sample_meta$Sex,
    row.names = sample_meta$filename,
    stringsAsFactors = FALSE
)

colData[] <- lapply(colData, function(x) {
    if (is.numeric(x)) x else as.numeric(x)
})
varying <- vapply(colData, function(x) {
    length(unique(x[!is.na(x)])) > 1L
}, logical(1))
if (!all(varying)) {
    message("[prelim] Dropping constant traits: ",
            paste(names(varying)[!varying], collapse = ", "))
    colData <- colData[, varying, drop = FALSE]
}
if (!ncol(colData)) {
    stop("No varying numeric traits remain in the sample table.")
}
message("[prelim] Samples: ", nrow(colData))
message("[prelim] Traits: ", paste(colnames(colData), collapse = ", "))

reports <- rownames(colData)
present <- file.exists(file.path(data_dir, reports))
if (!all(present)) {
    stop("Missing CpG reports:\n", paste(reports[!present], collapse = "\n"))
}

# getCpGs() does list.files(path) then hands bare basenames to
# bsseq::read.bismark(), which opens them relative to getwd(). So cwd must
# be the report directory while loading; RDS outputs still go to out_dir.

# Mouse autosomes + sex chroms + MT. Default getCpGs() chroms are human.
mouse_chroms <- c(paste0("chr", 1:19), "chrX", "chrY", "chrM")
bpp <- BiocParallel::MulticoreParam(workers = cpus)

# ---- Read and filter CpGs ---------------------------------------------------

if (!file.exists("Filtered_BSseq.rds")) {
    if (!file.exists("Unfiltered_BSseq.rds")) {
        bs <- tryCatch({
            setwd(data_dir)
            getCpGs(colData, path = data_dir, pattern = report_pattern,
                    chroms = mouse_chroms, BPPARAM = bpp,
                    file = file.path(out_dir, "Unfiltered_BSseq.rds"))
        }, finally = {
            setwd(out_dir)
        })
    } else {
        message("[resume] Loading Unfiltered_BSseq.rds")
        bs <- readRDS("Unfiltered_BSseq.rds")
    }
    if (!file.exists("CpG_Totals.txt")) {
        CpGtotals <- getCpGtotals(bs, file = "CpG_Totals.txt")
    } else {
        CpGtotals <- read_table("CpG_Totals.txt")
    }
    if (!plot_current("CpG_Totals.pdf")) {
        plotCpGtotals(CpGtotals, file = "CpG_Totals.pdf")
    }
    bs <- filterCpGs(bs, cov = 2, perSample = 0.75, file = "Filtered_BSseq.rds")
} else {
    message("[resume] Loading Filtered_BSseq.rds")
    bs <- readRDS("Filtered_BSseq.rds")
}

# Drop the MulticoreParam from getCpGs. WGCNA pickSoftThreshold uses
# foreach/%dopar% and will otherwise inherit that backend.
BiocParallel::register(BiocParallel::SerialParam())
WGCNA::disableWGCNAThreads()

# Region filter: vignette defaults (covMin=10, methSD=0.05) leave ~1.0M
# regions here; stricter cutoffs (20 / 0.10) keep ~43k. Override via env:
#   COMETHYL_REGION_COVMIN, COMETHYL_REGION_METHSD
region_covMin <- as.numeric(Sys.getenv("COMETHYL_REGION_COVMIN", unset = "20"))
region_methSD <- as.numeric(Sys.getenv("COMETHYL_REGION_METHSD", unset = "0.10"))
if (is.na(region_covMin) || region_covMin < 0) {
    stop("COMETHYL_REGION_COVMIN must be a non-negative number")
}
if (is.na(region_methSD) || region_methSD < 0) {
    stop("COMETHYL_REGION_METHSD must be a non-negative number")
}

# ---- Call and filter regions (CpG clusters) ---------------------------------

if (!file.exists("Filtered_Regions.txt")) {
    if (!file.exists("Unfiltered_Regions.txt")) {
        regions <- getRegions(bs, file = "Unfiltered_Regions.txt")
        plotRegionStats(regions, maxQuantile = 0.99,
                        file = "Unfiltered_Region_Plots.pdf")
        plotSDstats(regions, maxQuantile = 0.99,
                    file = "Unfiltered_SD_Plots.pdf")
    } else {
        message("[resume] Loading Unfiltered_Regions.txt")
        regions <- read_table("Unfiltered_Regions.txt")
    }
    if (!file.exists("Region_Totals.txt")) {
        regionTotals <- getRegionTotals(regions, file = "Region_Totals.txt")
        plotRegionTotals(regionTotals, file = "Region_Totals.pdf")
    }
    message("[prelim] Filtering regions: covMin=", region_covMin,
            ", methSD=", region_methSD)
    regions <- filterRegions(regions, covMin = region_covMin,
                             methSD = region_methSD,
                             file = "Filtered_Regions.txt")
    plotRegionStats(regions, maxQuantile = 0.99,
                    file = "Filtered_Region_Plots.pdf")
    plotSDstats(regions, maxQuantile = 0.99, file = "Filtered_SD_Plots.pdf")
} else {
    message("[resume] Loading Filtered_Regions.txt")
    regions <- read_table("Filtered_Regions.txt")
}
message("[prelim] Filtered regions: ", nrow(regions))
if (nrow(regions) > 80000L) {
    warning("[prelim] ", nrow(regions),
            " regions may still OOM at soft-power; consider raising ",
            "region_covMin / region_methSD")
}

# Integer-aligned n bins (avoids empty slots from geom_histogram/bin2d bins=30).
if (!file.exists("Filtered_Region_Plots_integer_n.png") ||
    !file.exists("Filtered_SD_Plots_integer_n.png")) {
    message("[prelim] Writing integer-n filtered region / SD plots")
    plot_region_stats_integer_n(regions,
                                file = "Filtered_Region_Plots_integer_n.pdf")
    plot_sd_stats_integer_n(regions,
                            file = "Filtered_SD_Plots_integer_n.pdf")
}

# ---- Methylation, PCs, soft power, modules ----------------------------------

if (!file.exists("Region_Methylation.rds")) {
    meth <- getRegionMeth(regions, bs = bs, file = "Region_Methylation.rds")
} else {
    message("[resume] Loading Region_Methylation.rds")
    meth <- readRDS("Region_Methylation.rds")
}

if (!file.exists("Adjusted_Region_Methylation.rds")) {
    mod <- model.matrix(~ 1, data = Biobase::pData(bs))
    if (!file.exists("Top_Principal_Components.rds")) {
        PCs <- getPCs(meth, mod = mod, file = "Top_Principal_Components.rds")
    } else {
        message("[resume] Loading Top_Principal_Components.rds")
        PCs <- readRDS("Top_Principal_Components.rds")
    }
    methAdj <- adjustRegionMeth(meth, PCs = PCs,
                                file = "Adjusted_Region_Methylation.rds")
} else {
    message("[resume] Loading Adjusted_Region_Methylation.rds")
    methAdj <- readRDS("Adjusted_Region_Methylation.rds")
}

if (!plot_current("Sample_Dendrogram.pdf")) {
    methAdj_labeled <- methAdj
    rownames(methAdj_labeled) <- sample_label_from_filename(rownames(methAdj))
    getDendro(methAdj_labeled, distance = "euclidean") %>%
        plotDendro(file = "Sample_Dendrogram.pdf", expandY = c(0.25, 0.08))
}

# Smaller blocks keep peak memory closer to what publicgrp jobs can hold.
soft_block_size <- 20000L
# Default getSoftPower() only tests 1:20. Fit at 20 was ~0.25 with high
# connectivity, so extend the diagnostic search to 40 (fit ~0.71).
# WGCNA::blockwiseModules() hard-caps power at 30, so modules must use <= 30
# even though the scale-free curve prefers 40.
soft_power_vector <- c(1:20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40)
soft_power_use <- 30L
soft_power_cap <- 30L  # blockwiseModules limit

# Adjacency / soft-threshold corType (env COMETHYL_COR_TYPE: pearson|bicor).
# ME–trait / cross-module plots still use bicor below.
adj_corType <- tolower(Sys.getenv("COMETHYL_COR_TYPE", unset = "bicor"))
if (!adj_corType %in% c("pearson", "bicor")) {
    stop("COMETHYL_COR_TYPE must be 'pearson' or 'bicor' (got ", adj_corType, ")")
}
message("[prelim] Adjacency corType: ", adj_corType)
if (!file.exists("Soft_Power.rds")) {
    sft <- getSoftPower(methAdj, corType = adj_corType,
                        powerVector = soft_power_vector,
                        blockSize = soft_block_size,
                        gcInterval = soft_block_size - 1L,
                        file = "Soft_Power.rds")
} else {
    message("[resume] Loading Soft_Power.rds")
    sft <- readRDS("Soft_Power.rds")
}
if (!plot_current("Soft_Power_Plots.pdf")) {
    plotSoftPower(sft, file = "Soft_Power_Plots.pdf")
}
message("[prelim] Soft-power auto-estimate: ", sft$powerEstimate)
if (!is.na(sft$powerEstimate) && sft$powerEstimate > soft_power_cap) {
    message("[prelim] Auto-estimate ", sft$powerEstimate,
            " exceeds WGCNA blockwiseModules cap (", soft_power_cap, ")")
}
if (soft_power_use > soft_power_cap) {
    message("[prelim] Clamping soft_power_use from ", soft_power_use,
            " to ", soft_power_cap)
    soft_power_use <- soft_power_cap
}
message("[prelim] Soft-power used for modules: ", soft_power_use)
if (soft_power_use %in% sft$fitIndices$Power) {
    row <- sft$fitIndices[sft$fitIndices$Power == soft_power_use, , drop = FALSE]
    message("[prelim] At power ", soft_power_use,
            ": SFT.R.sq=", round(row$SFT.R.sq, 3),
            ", mean.k=", round(row$mean.k., 1))
}
if (40L %in% sft$fitIndices$Power) {
    row40 <- sft$fitIndices[sft$fitIndices$Power == 40L, , drop = FALSE]
    message("[prelim] For reference, power 40: SFT.R.sq=",
            round(row40$SFT.R.sq, 3), ", mean.k=", round(row40$mean.k., 1),
            " (not usable in blockwiseModules)")
}

# Aim for ~1–2% regions assigned (comethyl papers ~0.5–2%).
# Tried: minSize=30 → ~95%; deepSplit=2/minSize=100 → 14.7%;
#        deepSplit=1/minSize=100 → 4.4%; deepSplit=1/minSize=200 → 100% grey.
# Override via env for scenario sweeps:
#   COMETHYL_DEEP_SPLIT, COMETHYL_MIN_MODULE_SIZE, COMETHYL_MERGE_CUT_HEIGHT
# reference: https://cemordaunt.github.io/comethyl/reference/getModules.html
module_deepSplit <- as.integer(Sys.getenv("COMETHYL_DEEP_SPLIT", unset = "2"))
module_mergeCutHeight <- as.numeric(Sys.getenv("COMETHYL_MERGE_CUT_HEIGHT",
                                               unset = "0.25"))
module_minSize <- as.integer(Sys.getenv("COMETHYL_MIN_MODULE_SIZE",
                                        unset = "150"))
if (is.na(module_deepSplit) || module_deepSplit < 0L || module_deepSplit > 4L) {
    stop("COMETHYL_DEEP_SPLIT must be an integer 0..4")
}
if (is.na(module_minSize) || module_minSize < 1L) {
    stop("COMETHYL_MIN_MODULE_SIZE must be a positive integer")
}
if (is.na(module_mergeCutHeight) || module_mergeCutHeight < 0 ||
    module_mergeCutHeight > 1) {
    stop("COMETHYL_MERGE_CUT_HEIGHT must be in [0, 1]")
}
message("[prelim] Module params: deepSplit=", module_deepSplit,
        ", minModuleSize=", module_minSize,
        ", mergeCutHeight=", module_mergeCutHeight)

if (!file.exists("Modules.rds")) {
    modules <- getModules(methAdj, power = soft_power_use, regions = regions,
                          maxBlockSize = soft_block_size, corType = adj_corType,
                          deepSplit = module_deepSplit,
                          minModuleSize = module_minSize,
                          mergeCutHeight = module_mergeCutHeight,
                          nThreads = 1L, file = "Modules.rds")
} else {
    message("[resume] Loading Modules.rds")
    modules <- readRDS("Modules.rds")
}
n_modules_total <- length(unique(modules$colors))
n_modules_assigned <- sum(unique(as.character(modules$colors)) != "grey")
n_regions <- length(modules$colors)
n_grey <- sum(modules$colors == "grey")
message("[prelim] Modules (incl. grey): ", n_modules_total,
        "; assigned: ", n_modules_assigned)
message("[prelim] Regions assigned: ", n_regions - n_grey, " / ", n_regions,
        " (", round(100 * (n_regions - n_grey) / n_regions, 2), "%)")
if (n_modules_assigned < 2L) {
    stop("[prelim] Fewer than 2 non-grey modules (minModuleSize=",
         module_minSize, ", deepSplit=", module_deepSplit,
         "). Lower minModuleSize and re-run.")
}

if (!plot_current("Region_Dendrograms.pdf")) {
    # WGCNA::labels2colors only has ~435 named colors. Extra modules become
    # labels like "peachpuff.2", which are not valid R colors and crash
    # plotDendroAndColors/rect(). Strip the ".N" suffix for plotting only;
    # module identities in Modules.rds / MEs are unchanged.
    modules_for_dendro <- modules
    modules_for_dendro$colors <- sub("\\.[0-9]+$", "",
                                     as.character(modules$colors))
    n_recycled <- sum(as.character(modules$colors) != modules_for_dendro$colors)
    if (n_recycled) {
        message("[prelim] Sanitizing ", n_recycled,
                " recycled WGCNA color labels for Region_Dendrograms.pdf")
    }
    tryCatch({
        plotRegionDendro(modules_for_dendro, file = "Region_Dendrograms.pdf")
    }, error = function(err) {
        message("[prelim] plotRegionDendro failed: ", conditionMessage(err))
        message("[prelim] Continuing without Region_Dendrograms.pdf")
    })
}
if (!file.exists("Modules.bed")) {
    tryCatch({
        BED <- getModuleBED(modules$regions, file = "Modules.bed")
    }, error = function(err) {
        message("[prelim] getModuleBED failed: ", conditionMessage(err))
    })
}

# ---- Module and sample correlations -----------------------------------------
# Cross-module plots exclude grey (unassigned) so it cannot drive clustering.

MEs <- modules$MEs
MEs_nongrey <- drop_grey_MEs(MEs)
# Short sample IDs for sample-facing dendrograms / heatmaps only.
MEs_labeled <- MEs_nongrey
rownames(MEs_labeled) <- sample_label_from_filename(rownames(MEs_nongrey))
message("[prelim] Cross-module plots use ", ncol(MEs_nongrey),
        " non-grey modules (dropped grey)")

if (!file.exists("Module_ME_Dendrogram.rds")) {
    moduleDendro <- getDendro(MEs_nongrey, distance = "bicor")
    saveRDS(moduleDendro, file = "Module_ME_Dendrogram.rds")
} else {
    message("[resume] Loading Module_ME_Dendrogram.rds")
    moduleDendro <- readRDS("Module_ME_Dendrogram.rds")
}
if (!plot_current("Module_ME_Dendrogram.pdf")) {
    plotDendro(moduleDendro, labelSize = 4, nBreaks = 5,
               file = "Module_ME_Dendrogram.pdf")
}

if (!plot_current("Module_Correlation_Heatmap.pdf")) {
    moduleCor <- getCor(MEs_nongrey, corType = "bicor")
    plotHeatmap(moduleCor, rowDendro = moduleDendro, colDendro = moduleDendro,
                file = "Module_Correlation_Heatmap.pdf")
    getMEtraitCor(MEs_nongrey, colData = MEs_nongrey, corType = "bicor",
                  robustY = TRUE, file = "Module_Correlation_Stats.txt")
}

if (!file.exists("Sample_ME_Dendrogram.rds")) {
    sampleDendro <- getDendro(MEs_labeled, transpose = TRUE, distance = "bicor")
    saveRDS(sampleDendro, file = "Sample_ME_Dendrogram.rds")
} else {
    message("[resume] Loading Sample_ME_Dendrogram.rds")
    sampleDendro <- readRDS("Sample_ME_Dendrogram.rds")
}
if (!plot_current("Sample_ME_Dendrogram.pdf")) {
    plotDendro(sampleDendro, labelSize = 3, nBreaks = 5,
               file = "Sample_ME_Dendrogram.pdf")
}

if (!plot_current("Sample_Correlation_Heatmap.pdf")) {
    sampleCor <- getCor(MEs_labeled, transpose = TRUE, corType = "bicor")
    plotHeatmap(sampleCor, rowDendro = sampleDendro, colDendro = sampleDendro,
                file = "Sample_Correlation_Heatmap.pdf")
}
if (!plot_current("Sample_ME_Heatmap.pdf")) {
    plotHeatmap(MEs_labeled, rowDendro = sampleDendro, colDendro = moduleDendro,
                legend.title = "Module\nEigennode",
                legend.position = c(0.37, 0.89),
                file = "Sample_ME_Heatmap.pdf")
}

# ---- Module-trait correlations ----------------------------------------------
# Stats table keeps all modules (incl. grey) for completeness; heatmaps exclude grey.

if (!file.exists("ME_Trait_Correlation_Stats.txt")) {
    MEtraitCor <- getMEtraitCor(MEs, colData = colData, corType = "bicor",
                                file = "ME_Trait_Correlation_Stats.txt")
} else {
    message("[resume] Loading ME_Trait_Correlation_Stats.txt")
    MEtraitCor <- read_table("ME_Trait_Correlation_Stats.txt")
}
MEtraitCor_plot <- MEtraitCor[as.character(MEtraitCor$module) != "grey", ,
                              drop = FALSE]

if (!file.exists("Trait_Dendrogram.rds")) {
    traitDendro <- getCor(MEs_nongrey, y = colData, corType = "bicor",
                          robustY = FALSE) %>%
        getDendro(transpose = TRUE)
    saveRDS(traitDendro, file = "Trait_Dendrogram.rds")
} else {
    message("[resume] Loading Trait_Dendrogram.rds")
    traitDendro <- readRDS("Trait_Dendrogram.rds")
}
if (!plot_current("Trait_Dendrogram.pdf")) {
    plotDendro(traitDendro, labelSize = 3.5, expandY = c(0.65, 0.08),
               file = "Trait_Dendrogram.pdf")
}

if (!plot_current("ME_Trait_Correlation_Heatmap.pdf")) {
    plotMEtraitCor(MEtraitCor_plot, moduleOrder = moduleDendro$order,
                   traitOrder = traitDendro$order,
                   file = "ME_Trait_Correlation_Heatmap.pdf")
}
if (!plot_current("Top_ME_Trait_Correlation_Heatmap.pdf")) {
    plotMEtraitCor(MEtraitCor_plot, moduleOrder = moduleDendro$order,
                   traitOrder = traitDendro$order, topOnly = TRUE,
                   label.type = "p", label.size = 4, label.nudge_y = 0,
                   legend.position = c(1.11, 0.795),
                   colColorMargins = c(-1, 4.75, 0.5, 10.1),
                   file = "Top_ME_Trait_Correlation_Heatmap.pdf",
                   width = 8.5, height = 4.25)
}

# ---- Treatment best-hit records + follow-up plots ---------------------------
# PBS is the reference (omitted from one-hots). Best hit per trait = non-grey
# module with the smallest bicor p vs that trait in ME_Trait_Correlation_Stats.

regions <- modules$regions
module_names <- colnames(MEs)

plot_saved <- function(path) {
    if (plot_current(path)) {
        message("[resume] Keeping ", sub("\\.pdf$", ".png", path))
        TRUE
    } else {
        FALSE
    }
}

# Ordinal Treatment + vs-PBS indicators present in colData.
tx_traits <- c("Treatment", "Treatment_WF", "Treatment_HDM", "Treatment_WFHDM")
tx_traits <- intersect(tx_traits, colnames(colData))

best_tx_hits <- NULL
if (length(tx_traits)) {
    hit_rows <- lapply(tx_traits, function(tr) {
        hits <- MEtraitCor[MEtraitCor$trait == tr &
                               MEtraitCor$module != "grey", , drop = FALSE]
        if (!nrow(hits)) return(NULL)
        hits[which.min(hits$p), , drop = FALSE]
    })
    best_tx_hits <- do.call(rbind, hit_rows)
    if (!is.null(best_tx_hits) && nrow(best_tx_hits)) {
        rownames(best_tx_hits) <- NULL
        # Stable trait order for the table.
        best_tx_hits$trait <- factor(best_tx_hits$trait, levels = tx_traits)
        best_tx_hits <- best_tx_hits[order(best_tx_hits$trait), , drop = FALSE]
        best_tx_hits$trait <- as.character(best_tx_hits$trait)
        utils::write.table(best_tx_hits, file = "Best_Treatment_Hits.txt",
                           sep = "\t", quote = FALSE, row.names = FALSE)
        message("[prelim] Best treatment hits (non-grey, min p):")
        for (i in seq_len(nrow(best_tx_hits))) {
            message(sprintf(
                "  %-16s -> %-12s bicor=%+.3f  p=%.4g",
                best_tx_hits$trait[i], best_tx_hits$module[i],
                best_tx_hits$bicor[i], best_tx_hits$p[i]
            ))
        }
    }
}

# Follow-up plots still use ordinal Treatment (PBS=0 ... WFHDM=3).
tx_trait <- "Treatment"
tx_module <- NULL
if (!is.null(best_tx_hits) && tx_trait %in% best_tx_hits$trait) {
    tx_module <- best_tx_hits$module[best_tx_hits$trait == tx_trait][[1]]
} else if (tx_trait %in% colnames(colData)) {
    hits <- MEtraitCor[MEtraitCor$trait == tx_trait &
                           MEtraitCor$module != "grey", ]
    tx_module <- if (nrow(hits)) hits$module[which.min(hits$p)] else NULL
}

tx_colors <- c(
    PBS = "#4C78A8",
    WF = "#F58518",
    HDM = "#54A24B",
    WFHDM = "#E45756"
)
trait_code <- setNames(seq_along(tx_levels) - 1L, tx_levels)

# Per-module meth/ME panels + dendrograms:
# Default OFF for all modules (341+ modules wastes disk). Prefer
# finalize_run_layout.sh which plots ONLY trait-significant modules into
# modules/Mxx_color/. Opt-in full dump: COMETHYL_PLOT_ALL_MODULES=1.
treatment_named <- colData$Treatment
names(treatment_named) <- rownames(colData)
plot_all_modules <- identical(Sys.getenv("COMETHYL_PLOT_ALL_MODULES", "0"), "1")
if (plot_all_modules) {
    message("[prelim] Plotting per-module meth/ME panels + dendrograms (ALL modules)")
    plot_all_module_panels(
        regions = regions,
        meth = meth,
        MEs = MEs,
        treatment = treatment_named,
        tx_levels = tx_levels,
        tx_colors = tx_colors
    )
} else {
    message("[prelim] Skipping all-module panels (set COMETHYL_PLOT_ALL_MODULES=1 ",
            "to enable; use finalize_run_layout.sh for sig-module figures)")
}

# Lightweight follow-up for the top ordinal Treatment module only (optional cue).
if (!is.null(tx_module)) {
    message("[prelim] Top Treatment module (ordinal): ", tx_module)
    dx_file <- paste0(tx_module, "_ME_Treatment_Dotplot.pdf")
    if (!plot_saved(dx_file)) {
        plotMEtraitDot(MEs[[tx_module]],
                       trait = colData[[tx_trait]],
                       traitCode = trait_code,
                       colors = tx_colors,
                       xlab = "Treatment",
                       ylab = paste(tx_module, "Module Eigennode"),
                       file = dx_file)
    }
} else {
    message("[prelim] No Treatment association module selected; skipping dotplot")
}

if (!is.null(tx_module) && "Sex_M" %in% colnames(colData)) {
    scatter_file <- paste0(tx_module, "_ME_Sex_M_Scatterplot.pdf")
    if (!plot_saved(scatter_file)) {
        plotMEtraitScatter(MEs[[tx_module]], trait = colData$Sex_M,
                           xlab = "Sex_M",
                           ylab = paste(tx_module, "Module Eigennode"),
                           file = scatter_file)
    }
}

# ---- Annotation and enrichment (mm10) ---------------------------------------
# Opt-in: COMETHYL_RUN_ENRICHMENT=1. Needs network (GREAT + BioMart).
# Ontologies: GO MF/BP/CC + Mouse Phenotype (mouse lung study).
# Default modules: Treatment ordinal hit + turquoise + blue when present.
run_enrichment <- identical(Sys.getenv("COMETHYL_RUN_ENRICHMENT", "0"), "1")
enrich_ontologies <- c(
    "GO Molecular Function",
    "GO Biological Process",
    "GO Cellular Component",
    "Mouse Phenotype"
)
if (run_enrichment) {
    interest <- unique(c(tx_module, "turquoise", "blue"))
    interest <- interest[!is.na(interest) & nzchar(interest)]
    interest <- intersect(interest, unique(as.character(regions$module)))
    interest <- setdiff(interest, "grey")
    if (!length(interest)) {
        message("[prelim] Enrichment requested but no non-grey modules to annotate")
    } else {
        message("[prelim] Annotation / enrichment for: ",
                paste(interest, collapse = ", "))
        anno_file <- paste0("Annotated_", paste(interest, collapse = "_"),
                            "_Module_Regions.txt")
        if (!file.exists(anno_file)) {
            tryCatch({
                regionsAnno <- annotateModule(regions, module = interest,
                                              genome = genome, file = anno_file)
                for (mod in interest) {
                    genes <- getGeneList(regionsAnno, module = mod)
                    utils::write.table(
                        genes, file = paste0(mod, "_Gene_List.txt"),
                        quote = FALSE, sep = "\t", row.names = FALSE
                    )
                }
            }, error = function(err) {
                message("[prelim] Annotation failed: ", conditionMessage(err))
            })
        } else {
            message("[resume] Keeping ", anno_file)
        }
        for (mod in interest) {
            enrich_file <- paste0(mod, "_Module_Enrichment.txt")
            if (file.exists(enrich_file)) {
                message("[resume] Keeping ", enrich_file)
                next
            }
            tryCatch({
                enrich <- enrichModule(
                    regions, module = mod, genome = genome,
                    ontologies = enrich_ontologies,
                    adjMethod = "fdr",
                    pvalue_threshold = 0.01,
                    min_region_hits = 2L,
                    file = enrich_file
                )
                plotEnrichment(
                    enrich,
                    file = paste0(mod, "_Module_Enrichment_Plot.pdf")
                )
            }, error = function(err) {
                message("[prelim] Enrichment failed for ", mod, ": ",
                        conditionMessage(err))
            })
        }
    }
} else {
    message("[prelim] Skipping annotation / enrichment ",
            "(set COMETHYL_RUN_ENRICHMENT=1 to enable)")
}

utils::write.csv(
    data.frame(Sample = rownames(colData), colData, check.names = FALSE),
    file = "colData_used.csv",
    row.names = FALSE
)
utils::write.csv(
    data.frame(Sample = rownames(trait_labels), trait_labels,
               check.names = FALSE),
    file = "trait_labels.csv",
    row.names = FALSE
)

pct_assigned <- round(100 * (n_regions - n_grey) / n_regions, 2)

fmt_hit <- function(tr) {
    if (is.null(best_tx_hits) || !tr %in% best_tx_hits$trait) {
        return(paste0("  ", tr, ": none"))
    }
    row <- best_tx_hits[best_tx_hits$trait == tr, , drop = FALSE][1, ]
    sprintf("  %s: %s (bicor=%+.3f, p=%.4g)",
            tr, row$module, row$bicor, row$p)
}
best_hit_lines <- if (length(tx_traits)) {
    c("best_treatment_hits (non-grey, min bicor p; PBS = reference):",
      vapply(tx_traits, fmt_hit, character(1)))
} else {
    "best_treatment_hits: none"
}

writeLines(c(
    paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("samples:", nrow(colData)),
    paste("traits:", paste(colnames(colData), collapse = ", ")),
    paste("genome:", genome),
    paste("filtered_regions:", nrow(regions)),
    paste0("region_filter: covMin=", region_covMin, ", methSD=", region_methSD),
    paste("soft_power_auto:", sft$powerEstimate),
    paste("soft_power_used:", soft_power_use),
    paste0("module_params: deepSplit=", module_deepSplit,
           ", minModuleSize=", module_minSize,
           ", mergeCutHeight=", module_mergeCutHeight),
    paste0("regions_assigned: ", n_regions - n_grey, " / ", n_regions,
           " (", pct_assigned, "%)"),
    paste("n_modules_assigned:", n_modules_assigned),
    paste("modules:", paste(module_names, collapse = ", ")),
    paste("treatment_module_ordinal:",
          if (is.null(tx_module)) "none" else tx_module),
    best_hit_lines,
    paste("annotation_enrichment:",
          if (run_enrichment) "enabled (GO + Mouse Phenotype)" else "skipped")
), con = "RUN_NOTES.txt")

writeLines(c(
    paste("run: deepSplit=", module_deepSplit,
          ", minModuleSize=", module_minSize,
          ", mergeCutHeight=", module_mergeCutHeight, sep = ""),
    paste("updated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    "",
    "Shared upstream:",
    paste0("  region filter: covMin=", region_covMin,
           ", methSD=", region_methSD),
    paste0("  soft_power_auto=", sft$powerEstimate,
           ", soft_power_used=", soft_power_use),
    "",
    "Module params (getModules):",
    paste("  deepSplit =", module_deepSplit),
    paste("  minModuleSize =", module_minSize),
    paste("  mergeCutHeight =", module_mergeCutHeight),
    paste("  power =", soft_power_use),
    paste("  corType =", adj_corType),
    "",
    "Results:",
    paste("  modules (incl grey):", n_modules_total),
    paste("  assigned modules:", n_modules_assigned),
    paste0("  regions assigned: ", n_regions - n_grey, " / ", n_regions,
           " (", pct_assigned, "%)"),
    paste0("  grey regions: ", n_grey, " (",
           round(100 * n_grey / n_regions, 2), "%)"),
    paste("  treatment_module_ordinal:",
          if (is.null(tx_module)) "none" else tx_module),
    "",
    "Best treatment hits (non-grey module with min bicor p):",
    "  PBS is reference (Treatment_WF/HDM/WFHDM = vs-PBS indicators;",
    "  Treatment = ordinal PBS=0, WF=1, HDM=2, WFHDM=3).",
    if (length(best_hit_lines) > 1L) best_hit_lines[-1] else "  (none)"
), con = "PARAMS.txt")

utils::capture.output(sessionInfo(), file = "sessionInfo.txt")

for (pdf in list.files(out_dir, pattern = "\\.pdf$", full.names = TRUE)) {
    ensure_png(pdf)
}

message("[prelim] Done. See ", file.path(out_dir, "RUN_NOTES.txt"))
