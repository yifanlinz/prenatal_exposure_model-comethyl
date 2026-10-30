#!/usr/bin/env Rscript
# CpG-cluster comethylation analysis of the GSE140730 example.
#
# This follows vignettes/CpG_Cluster_Analysis.Rmd in
# https://github.com/cemordaunt/comethyl (v1.3.0), with three practical
# differences:
#   1. CpG reports and outputs use the paths set by run_example.sh.
#   2. Expensive steps are skipped when their output file is already present,
#      so a resubmitted job continues instead of starting over.
#   3. The public GEO traits are Diagnosis_ASD and Study_EARLI. The vignette
#      also plots Gran and Bcell from the authors' unpublished sample sheet.
#      Those plots run when the columns exist. Otherwise the script plots the
#      module most strongly associated with Diagnosis_ASD.

lib <- Sys.getenv("COMETHYL_LIB", unset = "")
if (!nzchar(lib)) {
    stop("COMETHYL_LIB is empty. Launch this script from run_example.sh.")
}
.libPaths(c(lib, .libPaths()))

suppressPackageStartupMessages({
    library(comethyl)
    library(tidyverse)
})

data_dir <- Sys.getenv("COMETHYL_DATA")
out_dir <- Sys.getenv("COMETHYL_OUT")
traits_file <- Sys.getenv("COMETHYL_TRAITS")
sample_info_override <- Sys.getenv("COMETHYL_SAMPLE_INFO", unset = "")
cpus <- as.integer(Sys.getenv("COMETHYL_CPUS", unset = "4"))
if (is.na(cpus) || cpus < 1L) cpus <- 1L

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
setwd(out_dir)
message("[example] Writing results to ", out_dir)

# AnnotationHub / annotatr caches follow XDG_CACHE_HOME, set by the shell.
if (requireNamespace("AnnotationHub", quietly = TRUE)) {
    cache <- file.path(Sys.getenv("XDG_CACHE_HOME", unset = tempdir()),
                       "R", "AnnotationHub")
    dir.create(cache, recursive = TRUE, showWarnings = FALSE)
    AnnotationHub::setAnnotationHubOption("CACHE", value = cache)
}

options(stringsAsFactors = FALSE)
Sys.setenv(R_THREADS = 1)
# Large region sets are run single-threaded. See the package introduction.
WGCNA::disableWGCNAThreads()

read_table <- function(path) {
    utils::read.delim(path, check.names = FALSE)
}

# ---- Sample table -----------------------------------------------------------
# getCpGs() matches rownames to filenames with pmatch(), so the row name has
# to be the report filename (or a unique prefix of it). Trait columns have to
# be numeric.

if (nzchar(sample_info_override)) {
    if (!file.exists(sample_info_override)) {
        stop("COMETHYL_SAMPLE_INFO does not exist: ", sample_info_override)
    }
    message("[example] Using sample table ", sample_info_override)
    colData <- openxlsx::read.xlsx(sample_info_override, rowNames = TRUE)
} else {
    traits <- read_table(traits_file)
    numeric_cols <- c("Diagnosis_ASD", "Study_EARLI")
    missing_cols <- setdiff(numeric_cols, colnames(traits))
    if (length(missing_cols)) {
        stop("sample_traits.tsv is missing: ", paste(missing_cols, collapse = ", "))
    }
    colData <- as.data.frame(traits[, numeric_cols, drop = FALSE])
    rownames(colData) <- traits$filename
    openxlsx::write.xlsx(data.frame(Sample = rownames(colData), colData,
                                    check.names = FALSE),
                         file = "sample_info.xlsx", rowNames = FALSE)
    message("[example] Wrote sample_info.xlsx with ", nrow(colData), " samples")
}

colData[] <- lapply(colData, function(x) {
    if (is.numeric(x)) x else as.numeric(x)
})
varying <- vapply(colData, function(x) {
    length(unique(x[!is.na(x)])) > 1L
}, logical(1))
if (!all(varying)) {
    message("[example] Dropping constant traits: ",
            paste(names(varying)[!varying], collapse = ", "))
    colData <- colData[, varying, drop = FALSE]
}
if (!ncol(colData)) {
    stop("No varying numeric traits remain in the sample table.")
}

reports <- rownames(colData)
present <- file.exists(file.path(data_dir, reports))
if (!all(present)) {
    stop("Missing CpG reports:\n",
         paste(reports[!present], collapse = "\n"))
}

# The package default pattern starts with "*", which is not a valid regex.
report_pattern <- "CpG_report\\.txt\\.gz"
bpp <- BiocParallel::MulticoreParam(workers = cpus)

# ---- Read and filter CpGs ---------------------------------------------------

if (!file.exists("Filtered_BSseq.rds")) {
    if (!file.exists("Unfiltered_BSseq.rds")) {
        bs <- getCpGs(colData, path = data_dir, pattern = report_pattern,
                      BPPARAM = bpp, file = "Unfiltered_BSseq.rds")
    } else {
        message("[resume] Loading Unfiltered_BSseq.rds")
        bs <- readRDS("Unfiltered_BSseq.rds")
    }
    if (!file.exists("CpG_Totals.txt")) {
        CpGtotals <- getCpGtotals(bs, file = "CpG_Totals.txt")
    } else {
        CpGtotals <- read_table("CpG_Totals.txt")
    }
    if (!file.exists("CpG_Totals.pdf")) {
        plotCpGtotals(CpGtotals, file = "CpG_Totals.pdf")
    }
    bs <- filterCpGs(bs, cov = 2, perSample = 0.75, file = "Filtered_BSseq.rds")
} else {
    message("[resume] Loading Filtered_BSseq.rds")
    bs <- readRDS("Filtered_BSseq.rds")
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
    regions <- filterRegions(regions, covMin = 10, methSD = 0.05,
                             file = "Filtered_Regions.txt")
    plotRegionStats(regions, maxQuantile = 0.99,
                    file = "Filtered_Region_Plots.pdf")
    plotSDstats(regions, maxQuantile = 0.99, file = "Filtered_SD_Plots.pdf")
} else {
    message("[resume] Loading Filtered_Regions.txt")
    regions <- read_table("Filtered_Regions.txt")
}
message("[example] Filtered regions: ", nrow(regions))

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

if (!file.exists("Sample_Dendrogram.pdf")) {
    getDendro(methAdj, distance = "euclidean") %>%
        plotDendro(file = "Sample_Dendrogram.pdf", expandY = c(0.25, 0.08))
}

if (!file.exists("Soft_Power.rds")) {
    sft <- getSoftPower(methAdj, corType = "pearson", file = "Soft_Power.rds")
} else {
    message("[resume] Loading Soft_Power.rds")
    sft <- readRDS("Soft_Power.rds")
}
if (!file.exists("Soft_Power_Plots.pdf")) {
    plotSoftPower(sft, file = "Soft_Power_Plots.pdf")
}
message("[example] Soft-power estimate: ", sft$powerEstimate)

if (!file.exists("Modules.rds")) {
    modules <- getModules(methAdj, power = sft$powerEstimate, regions = regions,
                          corType = "pearson", file = "Modules.rds")
} else {
    message("[resume] Loading Modules.rds")
    modules <- readRDS("Modules.rds")
}
if (!file.exists("Region_Dendrograms.pdf")) {
    plotRegionDendro(modules, file = "Region_Dendrograms.pdf")
}
if (!file.exists("Modules.bed")) {
    BED <- getModuleBED(modules$regions, file = "Modules.bed")
}

# ---- Module and sample correlations -----------------------------------------

MEs <- modules$MEs
if (!file.exists("Module_ME_Dendrogram.rds")) {
    moduleDendro <- getDendro(MEs, distance = "bicor")
    saveRDS(moduleDendro, file = "Module_ME_Dendrogram.rds")
} else {
    message("[resume] Loading Module_ME_Dendrogram.rds")
    moduleDendro <- readRDS("Module_ME_Dendrogram.rds")
}
if (!file.exists("Module_ME_Dendrogram.pdf")) {
    plotDendro(moduleDendro, labelSize = 4, nBreaks = 5,
               file = "Module_ME_Dendrogram.pdf")
}

if (!file.exists("Module_Correlation_Heatmap.pdf")) {
    moduleCor <- getCor(MEs, corType = "bicor")
    plotHeatmap(moduleCor, rowDendro = moduleDendro, colDendro = moduleDendro,
                file = "Module_Correlation_Heatmap.pdf")
    getMEtraitCor(MEs, colData = MEs, corType = "bicor", robustY = TRUE,
                  file = "Module_Correlation_Stats.txt")
}

if (!file.exists("Sample_ME_Dendrogram.rds")) {
    sampleDendro <- getDendro(MEs, transpose = TRUE, distance = "bicor")
    saveRDS(sampleDendro, file = "Sample_ME_Dendrogram.rds")
} else {
    message("[resume] Loading Sample_ME_Dendrogram.rds")
    sampleDendro <- readRDS("Sample_ME_Dendrogram.rds")
}
if (!file.exists("Sample_ME_Dendrogram.pdf")) {
    plotDendro(sampleDendro, labelSize = 3, nBreaks = 5,
               file = "Sample_ME_Dendrogram.pdf")
}

if (!file.exists("Sample_Correlation_Heatmap.pdf")) {
    sampleCor <- getCor(MEs, transpose = TRUE, corType = "bicor")
    plotHeatmap(sampleCor, rowDendro = sampleDendro, colDendro = sampleDendro,
                file = "Sample_Correlation_Heatmap.pdf")
}
if (!file.exists("Sample_ME_Heatmap.pdf")) {
    plotHeatmap(MEs, rowDendro = sampleDendro, colDendro = moduleDendro,
                legend.title = "Module\nEigennode",
                legend.position = c(0.37, 0.89),
                file = "Sample_ME_Heatmap.pdf")
}

# ---- Module-trait correlations ----------------------------------------------

if (!file.exists("ME_Trait_Correlation_Stats.txt")) {
    MEtraitCor <- getMEtraitCor(MEs, colData = colData, corType = "bicor",
                                file = "ME_Trait_Correlation_Stats.txt")
} else {
    message("[resume] Loading ME_Trait_Correlation_Stats.txt")
    MEtraitCor <- read_table("ME_Trait_Correlation_Stats.txt")
}

if (!file.exists("Trait_Dendrogram.rds")) {
    traitDendro <- getCor(MEs, y = colData, corType = "bicor",
                          robustY = FALSE) %>%
        getDendro(transpose = TRUE)
    saveRDS(traitDendro, file = "Trait_Dendrogram.rds")
} else {
    message("[resume] Loading Trait_Dendrogram.rds")
    traitDendro <- readRDS("Trait_Dendrogram.rds")
}
if (!file.exists("Trait_Dendrogram.pdf")) {
    plotDendro(traitDendro, labelSize = 3.5, expandY = c(0.65, 0.08),
               file = "Trait_Dendrogram.pdf")
}

if (!file.exists("ME_Trait_Correlation_Heatmap.pdf")) {
    plotMEtraitCor(MEtraitCor, moduleOrder = moduleDendro$order,
                   traitOrder = traitDendro$order,
                   file = "ME_Trait_Correlation_Heatmap.pdf")
}
if (!file.exists("Top_ME_Trait_Correlation_Heatmap.pdf")) {
    plotMEtraitCor(MEtraitCor, moduleOrder = moduleDendro$order,
                   traitOrder = traitDendro$order, topOnly = TRUE,
                   label.type = "p", label.size = 4, label.nudge_y = 0,
                   legend.position = c(1.11, 0.795),
                   colColorMargins = c(-1, 4.75, 0.5, 10.1),
                   file = "Top_ME_Trait_Correlation_Heatmap.pdf",
                   width = 8.5, height = 4.25)
}

# Vignette follow-up plots. Module colors are assigned by WGCNA and are not
# guaranteed to match the paper when the software or the sample sheet differs.
regions <- modules$regions
module_names <- colnames(MEs)

plot_saved <- function(path) {
    if (file.exists(path)) {
        message("[resume] Keeping ", path)
        TRUE
    } else {
        FALSE
    }
}

if ("Diagnosis_ASD" %in% colnames(colData)) {
    dx_module <- if ("bisque4" %in% module_names) {
        "bisque4"
    } else {
        hits <- MEtraitCor[MEtraitCor$trait == "Diagnosis_ASD" &
                               MEtraitCor$module != "grey", ]
        hits$module[which.min(hits$p)]
    }
    message("[example] Diagnosis module: ", dx_module)
    dx_file <- paste0(dx_module, "_ME_Diagnosis_Dotplot.pdf")
    if (!plot_saved(dx_file)) {
        plotMEtraitDot(MEs[[dx_module]], trait = colData$Diagnosis_ASD,
                       traitCode = c("TD" = 0, "ASD" = 1),
                       colors = c("TD" = "#3366CC", "ASD" = "#FF3366"),
                       xlab = "Diagnosis",
                       ylab = paste(dx_module, "Module Eigennode"),
                       file = dx_file)
    }
    heat_file <- paste0(dx_module, "_Module_Methylation_Diagnosis_Heatmap.pdf")
    if (!plot_saved(heat_file)) {
        plotMethTrait(dx_module, regions = regions, meth = meth,
                      trait = colData$Diagnosis_ASD,
                      traitCode = c("TD" = 0, "ASD" = 1),
                      traitColors = c("TD" = "#3366CC", "ASD" = "#FF3366"),
                      trait.legend.title = "Diagnosis",
                      file = heat_file)
    }
} else {
    dx_module <- NULL
    message("[example] Diagnosis_ASD is not in the sample table; skipping diagnosis plots")
}

cell_module <- if ("paleturquoise" %in% module_names) "paleturquoise" else NULL
for (cell in c("Gran", "Bcell")) {
    if (!cell %in% colnames(colData)) next
    use_module <- cell_module
    if (is.null(use_module)) {
        hits <- MEtraitCor[MEtraitCor$trait == cell & MEtraitCor$module != "grey", ]
        use_module <- hits$module[which.min(hits$p)]
    }
    scatter_file <- paste0(use_module, "_ME_", cell, "_Scatterplot.pdf")
    if (!plot_saved(scatter_file)) {
        plotMEtraitScatter(MEs[[use_module]], trait = colData[[cell]],
                           xlab = cell,
                           ylab = paste(use_module, "Module Eigennode"),
                           file = scatter_file)
    }
    heat_file <- paste0(use_module, "_Module_Methylation_", cell, "_Heatmap.pdf")
    if (!plot_saved(heat_file)) {
        plotMethTrait(use_module, regions = regions, meth = meth,
                      trait = colData[[cell]],
                      trait.legend.title = cell,
                      file = heat_file)
    }
}

# ---- Annotation and enrichment ----------------------------------------------
# GREAT and Ensembl are remote services. A failure here should not throw away
# the network that was just built.

interest <- unique(c(dx_module, if (!is.null(cell_module)) cell_module))
interest <- interest[!is.na(interest) & nzchar(interest)]
if (length(interest)) {
    anno_file <- paste0("Annotated_", paste(interest, collapse = "_"),
                        "_Module_Regions.txt")
    if (!file.exists(anno_file)) {
        tryCatch({
            regionsAnno <- annotateModule(regions, module = interest,
                                          genome = "hg38", file = anno_file)
            for (mod in interest) {
                genes <- getGeneList(regionsAnno, module = mod)
                utils::write.table(genes,
                                   file = paste0(mod, "_Gene_List.txt"),
                                   quote = FALSE, sep = "\t", row.names = FALSE)
            }
        }, error = function(err) {
            message("[example] Annotation failed: ", conditionMessage(err))
        })
    }
    for (mod in interest) {
        enrich_file <- paste0(mod, "_Module_Enrichment.txt")
        if (file.exists(enrich_file)) next
        tryCatch({
            enrich <- enrichModule(regions, module = mod, genome = "hg38",
                                   file = enrich_file)
            plotEnrichment(enrich, file = paste0(mod, "_Module_Enrichment_Plot.pdf"))
        }, error = function(err) {
            message("[example] Enrichment failed for ", mod, ": ",
                    conditionMessage(err))
        })
    }
}

utils::writeLines(c(
    paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("samples:", nrow(colData)),
    paste("traits:", paste(colnames(colData), collapse = ", ")),
    paste("filtered_regions:", nrow(regions)),
    paste("soft_power:", sft$powerEstimate),
    paste("modules:", paste(module_names, collapse = ", ")),
    paste("diagnosis_module:", if (is.null(dx_module)) "none" else dx_module)
), con = "RUN_NOTES.txt")
utils::capture.output(sessionInfo(), file = "sessionInfo.txt")
message("[example] Done. See ", file.path(out_dir, "RUN_NOTES.txt"))
