#!/usr/bin/env Rscript
# Consensus comethylation network for the prenatal-exposure mouse EMSeq cohort.
#
# Locked choices (see 03_consensus-module/README.md):
#   * Reference dataset: males. Females are aligned to the male CpG universe.
#   * Chromosomes: autosomes chr1-19. Sex chromosomes and chrM are not read.
#   * CpG filter (vignette): cov = 3, perSample = 0.75, applied within sex.
#   * Regions: covMin = 20. Joint rule default is SD >= 0.10 in BOTH sexes
#     (joint_sd_all). The male reference is prefiltered at that same SD,
#     which drops only regions the joint rule would drop anyway.
#     covMin=10 / SD 0.05 left ~850k regions and was OOM-killed at soft-power.
#     COMETHYL_JOINT_SD_MODE=any keeps regions with SD >= threshold in either
#     sex and sets the male prefilter to methSD = 0.
#   * Network: Pearson, signed, deepSplit = 2, minModuleSize = 100,
#     mergeCutHeight = 0.25, maxBlockSize = 20000, power capped at 30.
#   * Within each sex, getPCs() + adjustRegionMeth() adjusts the surrogate
#     PCs (v1). Sex is not a trait. Exposure traits are not protected.
#   * Module-trait correlation: bicor, exposure columns only.
#   * Annotation, when enabled: mm10, GO + Mouse Phenotype.

lib <- Sys.getenv("COMETHYL_LIB", unset = "")
if (!nzchar(lib)) {
    stop("COMETHYL_LIB is empty. Launch this script from run_consensus.sh.")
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

repo <- "/home/yfzlin/prenatal_exposure_model-comethyl"
prelim_dir <- Sys.getenv("COMETHYL_PRELIM_SCRIPTS",
                         unset = file.path(repo, "02_prelim"))
integer_n_helper <- file.path(prelim_dir, "plot_region_stats_integer_n.R")
module_panels_helper <- file.path(prelim_dir, "plot_module_panels.R")
if (!file.exists(integer_n_helper)) {
    stop("Missing integer-n plot helper: ", integer_n_helper)
}
if (!file.exists(module_panels_helper)) {
    stop("Missing module-panel helper: ", module_panels_helper)
}
source(integer_n_helper)
source(module_panels_helper)

if (!nzchar(data_dir) || !dir.exists(data_dir)) {
    stop("COMETHYL_DATA is missing or not a directory: ", data_dir)
}
if (!nzchar(sample_info_path) || !file.exists(sample_info_path)) {
    stop("COMETHYL_SAMPLE_INFO does not exist: ", sample_info_path)
}
if (!nzchar(out_dir)) {
    stop("COMETHYL_OUT is empty.")
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
male_dir <- file.path(out_dir, "males")
female_dir <- file.path(out_dir, "females")
shared_dir <- file.path(out_dir, "shared")
for (d in c(male_dir, female_dir, shared_dir)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
setwd(out_dir)

message("[consensus] Results: ", out_dir)
message("[consensus] CpG reports: ", data_dir)
message("[consensus] Sample info: ", sample_info_path)
message("[consensus] Genome: ", genome)

options(stringsAsFactors = FALSE)
Sys.setenv(R_THREADS = 1)
WGCNA::disableWGCNAThreads()

# ---- Parameters -------------------------------------------------------------

cpg_cov <- as.numeric(Sys.getenv("COMETHYL_CPG_COV", unset = "3"))
cpg_perSample <- as.numeric(Sys.getenv("COMETHYL_CPG_PERSAMPLE", unset = "0.75"))
region_covMin <- as.numeric(Sys.getenv("COMETHYL_REGION_COVMIN", unset = "20"))
joint_meth_sd <- as.numeric(Sys.getenv("COMETHYL_JOINT_METH_SD", unset = "0.10"))
joint_mode <- tolower(Sys.getenv("COMETHYL_JOINT_SD_MODE", unset = "all"))
module_deepSplit <- as.integer(Sys.getenv("COMETHYL_DEEP_SPLIT", unset = "2"))
module_minSize <- as.integer(Sys.getenv("COMETHYL_MIN_MODULE_SIZE", unset = "100"))
module_mergeCutHeight <- as.numeric(Sys.getenv("COMETHYL_MERGE_CUT_HEIGHT",
                                               unset = "0.25"))
soft_block_size <- as.integer(Sys.getenv("COMETHYL_MAX_BLOCK_SIZE", unset = "20000"))
soft_power_cap <- 30L
soft_power_vector <- c(1:20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40)
r2_cut <- 0.8
autosomes <- paste0("chr", 1:19)

if (!joint_mode %in% c("all", "any")) {
    stop("COMETHYL_JOINT_SD_MODE must be 'all' or 'any' (got ", joint_mode, ")")
}
if (is.na(cpg_cov) || cpg_cov < 0) stop("COMETHYL_CPG_COV must be >= 0")
if (is.na(cpg_perSample) || cpg_perSample <= 0 || cpg_perSample > 1) {
    stop("COMETHYL_CPG_PERSAMPLE must be in (0, 1]")
}
if (is.na(region_covMin) || region_covMin < 0) {
    stop("COMETHYL_REGION_COVMIN must be >= 0")
}
if (is.na(joint_meth_sd) || joint_meth_sd < 0) {
    stop("COMETHYL_JOINT_METH_SD must be >= 0")
}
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
if (is.na(soft_block_size) || soft_block_size < 1000L) {
    stop("COMETHYL_MAX_BLOCK_SIZE must be >= 1000")
}

# joint_sd_all: male SD prefilter matches the joint threshold.
# joint_sd_any: male prefilter is coverage only, so female-only variable
# regions are still present when the joint rule is applied.
ref_methSD <- if (joint_mode == "all") joint_meth_sd else 0

message("[consensus] CpG filter: cov=", cpg_cov, ", perSample=", cpg_perSample)
message("[consensus] Reference regions: covMin=", region_covMin,
        ", methSD=", ref_methSD, " (joint mode=", joint_mode,
        ", joint SD=", joint_meth_sd, ")")
message("[consensus] Modules: deepSplit=", module_deepSplit,
        ", minModuleSize=", module_minSize,
        ", mergeCutHeight=", module_mergeCutHeight,
        ", maxBlockSize=", soft_block_size, ", corType=pearson")
sig_module_figures <- identical(Sys.getenv("COMETHYL_SIG_MODULE_FIGURES", "0"), "1")
sig_p_cut <- as.numeric(Sys.getenv("COMETHYL_SIG_P", unset = "0.05"))
if (is.na(sig_p_cut) || sig_p_cut <= 0 || sig_p_cut > 1) {
    stop("COMETHYL_SIG_P must be in (0, 1]")
}
message("[consensus] Significant-module figures: ",
        if (sig_module_figures) paste0("shared/modules, nominal p < ", sig_p_cut)
        else "off (all-module panels under each sex)")

# ---- Helpers ----------------------------------------------------------------

read_table <- function(path) {
    utils::read.delim(path, check.names = FALSE)
}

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
    if (grepl("(Run_Summary|Module_Discovery)\\.pdf$", pdf_file)) {
        return(invisible(NULL))
    }
    if (!file.exists(pdf_file)) return(invisible(NULL))
    pdftoppm <- Sys.which("pdftoppm")
    if (!nzchar(pdftoppm)) {
        message("[consensus] pdftoppm not found; skipping PNG for ",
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
    if (length(existing)) unlink(existing)
    message("[consensus] Writing PNG for ", basename(pdf_file))
    status <- system2(pdftoppm,
                      c("-png", "-r", as.character(dpi), pdf_file, stem))
    if (!identical(status, 0L)) {
        message("[consensus] pdftoppm failed for ", basename(pdf_file),
                " (status ", status, ")")
        return(invisible(status))
    }
    pages <- list.files(
        dirname(pdf_file),
        pattern = paste0("^", stem_re, "-[0-9]+\\.png$"),
        full.names = TRUE
    )
    if (length(pages) == 1L) file.rename(pages, paste0(stem, ".png"))
    if (length(png_for(pdf_file))) unlink(pdf_file)
    invisible(status)
}

region_ids <- function(regions) {
    if ("RegionID" %in% colnames(regions)) {
        as.character(regions$RegionID)
    } else {
        rownames(regions)
    }
}

exposure_colData <- function(meta, label) {
    tx_levels <- c("PBS", "WF", "HDM", "WFHDM")
    unknown <- setdiff(unique(meta$Treatment), tx_levels)
    if (length(unknown)) {
        stop("Unexpected Treatment values: ", paste(unknown, collapse = ", "))
    }
    col_df <- data.frame(
        Treatment_WF = as.integer(meta$Treatment == "WF"),
        Treatment_HDM = as.integer(meta$Treatment == "HDM"),
        Treatment_WFHDM = as.integer(meta$Treatment == "WFHDM"),
        Treatment = as.numeric(factor(meta$Treatment, levels = tx_levels)) - 1,
        row.names = meta$filename,
        check.names = FALSE
    )
    col_df[] <- lapply(col_df, function(x) {
        if (is.numeric(x)) x else as.numeric(x)
    })
    varying <- vapply(col_df, function(x) {
        length(unique(x[!is.na(x)])) > 1L
    }, logical(1))
    if (!all(varying)) {
        message("[consensus] ", label, ": dropping constant traits: ",
                paste(names(varying)[!varying], collapse = ", "))
        col_df <- col_df[, varying, drop = FALSE]
    }
    if (!ncol(col_df)) {
        stop(label, ": no varying exposure traits remain.")
    }
    message("[consensus] ", label, " samples: ", nrow(col_df),
            "; traits: ", paste(colnames(col_df), collapse = ", "))
    col_df
}

load_or_read_cpgs <- function(col_df, unfiltered_file) {
    if (file.exists(unfiltered_file)) {
        message("[resume] Loading ", unfiltered_file)
        return(readRDS(unfiltered_file))
    }
    bpp <- BiocParallel::MulticoreParam(workers = cpus)
    bs <- tryCatch({
        setwd(data_dir)
        getCpGs(col_df, path = data_dir, pattern = report_pattern,
                chroms = autosomes, BPPARAM = bpp,
                file = unfiltered_file)
    }, finally = {
        setwd(out_dir)
    })
    BiocParallel::register(BiocParallel::SerialParam())
    WGCNA::disableWGCNAThreads()
    bs
}

assert_autosomes <- function(regions) {
    chr_col <- intersect(c("chr", "seqnames", "Chr"), colnames(regions))
    if (!length(chr_col)) {
        stop("Region table has no chromosome column.")
    }
    chr_col <- chr_col[[1]]
    bad <- setdiff(unique(as.character(regions[[chr_col]])), autosomes)
    if (length(bad)) {
        stop("Non-autosomal regions present: ", paste(bad, collapse = ", "))
    }
    invisible(chr_col)
}

align_meth <- function(meth, samples, label) {
    missing <- setdiff(samples, colnames(meth))
    if (length(missing)) {
        stop(label, " methylation is missing samples: ",
             paste(missing, collapse = ", "))
    }
    extra <- setdiff(colnames(meth), samples)
    if (length(extra)) {
        message("[consensus] ", label, ": dropping ", length(extra),
                " methylation columns not in the sample table")
    }
    meth[, samples, drop = FALSE]
}

me_colors <- function(me) {
    colnames(me) <- sub("^ME", "", colnames(me))
    me
}

# Lowest power at which both sexes have R^2 >= 0.8 and a negative slope.
# If that power does not exist, use the power <= 30 that maximizes the
# worse of the two R^2 values (preferring powers with a negative slope
# in both sexes).
choose_consensus_power <- function(sft_m, sft_f, cap, r2) {
    fi_m <- sft_m$fitIndices
    fi_f <- sft_f$fitIndices
    powers <- intersect(fi_m$Power, fi_f$Power)
    powers <- powers[powers <= cap]
    if (!length(powers)) stop("No shared soft-power values at or below ", cap)
    m <- fi_m[match(powers, fi_m$Power), , drop = FALSE]
    f <- fi_f[match(powers, fi_f$Power), , drop = FALSE]
    both <- m$SFT.R.sq >= r2 & f$SFT.R.sq >= r2 & m$slope < 0 & f$slope < 0
    if (any(both, na.rm = TRUE)) {
        return(list(
            power = min(powers[which(both)]),
            rule = paste0("lowest power <= ", cap, " with R^2 >= ", r2,
                          " and negative slope in both sexes")
        ))
    }
    neg <- m$slope < 0 & f$slope < 0
    score <- pmin(m$SFT.R.sq, f$SFT.R.sq)
    if (any(neg, na.rm = TRUE)) {
        score[!neg | is.na(score)] <- -Inf
        rule <- paste0("fallback: R^2 ", r2,
                       " not met in both sexes; power <= ", cap,
                       " maximizing the worse R^2 among negative-slope powers")
    } else {
        score[is.na(score)] <- -Inf
        rule <- paste0("fallback: no shared negative slope; power <= ", cap,
                       " maximizing the worse R^2")
    }
    list(power = powers[which.max(score)], rule = rule)
}

fit_at <- function(sft, power) {
    fi <- sft$fitIndices
    if (!power %in% fi$Power) return(NULL)
    fi[fi$Power == power, , drop = FALSE]
}

# ---- Sample table -----------------------------------------------------------

sample_meta <- utils::read.csv(sample_info_path, check.names = FALSE,
                               stringsAsFactors = FALSE)
required_cols <- c("Sample_id", "Label", "Treatment", "Sex")
missing_cols <- setdiff(required_cols, colnames(sample_meta))
if (length(missing_cols)) {
    stop("sample_info.csv is missing: ", paste(missing_cols, collapse = ", "))
}
if (anyDuplicated(sample_meta$Sample_id)) stop("Duplicate Sample_id values")
if (anyDuplicated(sample_meta$Label)) stop("Duplicate Label values")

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
sample_meta$filename <- vapply(sample_meta$Sample_id, match_report, character(1))
filename_to_label <- setNames(sample_meta$Label, sample_meta$filename)
sample_label_from_filename <- function(x) {
    labs <- unname(filename_to_label[as.character(x)])
    missing <- is.na(labs)
    if (any(missing)) {
        labs[missing] <- sub("_bismark.*$", "", as.character(x)[missing])
    }
    labs
}

sample_meta <- sample_meta[sample_meta$Sex %in% c("F", "M"), , drop = FALSE]
if (!nrow(sample_meta)) stop("No samples with Sex F or M.")
male_meta <- sample_meta[sample_meta$Sex == "M", , drop = FALSE]
female_meta <- sample_meta[sample_meta$Sex == "F", , drop = FALSE]
if (!nrow(male_meta) || !nrow(female_meta)) {
    stop("Both sexes are required (males=", nrow(male_meta),
         ", females=", nrow(female_meta), ")")
}

tx_levels <- c("PBS", "WF", "HDM", "WFHDM")
tx_counts <- table(
    Sex = factor(sample_meta$Sex, levels = c("M", "F")),
    Treatment = factor(sample_meta$Treatment, levels = tx_levels)
)
message("[consensus] Treatment counts (rows are sex):")
print(tx_counts)
utils::write.csv(as.data.frame.matrix(tx_counts),
                 file = file.path(shared_dir, "Treatment_Counts_bySex.csv"))

col_males <- exposure_colData(male_meta, "males")
col_females <- exposure_colData(female_meta, "females")

trait_labels_for <- function(meta) {
    data.frame(
        Label = meta$Label,
        Treatment = factor(meta$Treatment, levels = tx_levels),
        Sex = meta$Sex,
        row.names = meta$filename,
        stringsAsFactors = FALSE
    )
}
labels_males <- trait_labels_for(male_meta)
labels_females <- trait_labels_for(female_meta)

reports <- c(rownames(col_males), rownames(col_females))
present <- file.exists(file.path(data_dir, reports))
if (!all(present)) {
    stop("Missing CpG reports:\n", paste(reports[!present], collapse = "\n"))
}

writeLines(c(
    paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    "reference: males",
    "chromosomes: chr1-19",
    paste("cpg_filter: cov=", cpg_cov, ", perSample=", cpg_perSample, sep = ""),
    paste("reference_region_filter: covMin=", region_covMin,
          ", methSD=", ref_methSD, sep = ""),
    paste("joint_sd_mode:", joint_mode),
    paste("joint_meth_sd:", joint_meth_sd),
    paste("samples_male:", nrow(col_males)),
    paste("samples_female:", nrow(col_females)),
    paste("traits_male:", paste(colnames(col_males), collapse = ", ")),
    paste("traits_female:", paste(colnames(col_females), collapse = ", ")),
    "network: pearson, signed",
    "me_trait: bicor",
    paste("pc_adjustment: within-sex getPCs + adjustRegionMeth (v1;",
          "exposures not protected)"),
    paste0("module_params: deepSplit=", module_deepSplit,
           ", minModuleSize=", module_minSize,
           ", mergeCutHeight=", module_mergeCutHeight,
           ", maxBlockSize=", soft_block_size),
    paste("genome:", genome),
    "status: running"
), con = file.path(out_dir, "PARAMS.txt"))

# ---- Males: reference CpGs and regions --------------------------------------

male_unfiltered <- file.path(male_dir, "Unfiltered_BSseq.rds")
male_filtered <- file.path(male_dir, "Filtered_BSseq.rds")
male_regions_file <- file.path(male_dir, "Filtered_Regions.txt")
male_meth_file <- file.path(male_dir, "Region_Methylation.rds")

if (!file.exists(male_filtered)) {
    bs_m <- load_or_read_cpgs(col_males, male_unfiltered)
    if (!file.exists(file.path(male_dir, "CpG_Totals.txt"))) {
        cpg_totals <- getCpGtotals(bs_m, file = file.path(male_dir, "CpG_Totals.txt"))
        plotCpGtotals(cpg_totals, file = file.path(male_dir, "CpG_Totals.pdf"))
    }
    message("[consensus] Filtering male CpGs: cov=", cpg_cov,
            ", perSample=", cpg_perSample)
    bs_m <- filterCpGs(bs_m, cov = cpg_cov, perSample = cpg_perSample,
                       file = male_filtered)
    rm(bs_m)
    gc()
}

if (!file.exists(male_regions_file)) {
    message("[resume] Loading ", male_filtered)
    bs_m <- readRDS(male_filtered)
    male_regions_raw <- file.path(male_dir, "Unfiltered_Regions.txt")
    if (!file.exists(male_regions_raw)) {
        regions_m <- getRegions(bs_m, file = male_regions_raw)
        plotRegionStats(regions_m, maxQuantile = 0.99,
                        file = file.path(male_dir, "Unfiltered_Region_Plots.pdf"))
        plotSDstats(regions_m, maxQuantile = 0.99,
                    file = file.path(male_dir, "Unfiltered_SD_Plots.pdf"))
    } else {
        message("[resume] Loading ", male_regions_raw)
        regions_m <- read_table(male_regions_raw)
    }
    if (!file.exists(file.path(male_dir, "Region_Totals.txt"))) {
        region_totals <- getRegionTotals(
            regions_m, file = file.path(male_dir, "Region_Totals.txt"))
        plotRegionTotals(region_totals,
                         file = file.path(male_dir, "Region_Totals.pdf"))
    }
    message("[consensus] Filtering male regions: covMin=", region_covMin,
            ", methSD=", ref_methSD)
    regions_m <- filterRegions(regions_m, covMin = region_covMin,
                               methSD = ref_methSD, file = male_regions_file)
    plotRegionStats(regions_m, maxQuantile = 0.99,
                    file = file.path(male_dir, "Filtered_Region_Plots.pdf"))
    plotSDstats(regions_m, maxQuantile = 0.99,
                file = file.path(male_dir, "Filtered_SD_Plots.pdf"))
    plot_region_stats_integer_n(
        regions_m,
        file = file.path(male_dir, "Filtered_Region_Plots_integer_n.pdf"))
    plot_sd_stats_integer_n(
        regions_m,
        file = file.path(male_dir, "Filtered_SD_Plots_integer_n.pdf"))
    rm(bs_m, regions_m)
    gc()
}

regions_m <- read_table(male_regions_file)
assert_autosomes(regions_m)
message("[consensus] Male reference regions: ", nrow(regions_m))
if (nrow(regions_m) > 80000L) {
    warning("[consensus] ", nrow(regions_m),
            " male regions. The pooled covMin=10 / methSD=0.05 network ",
            "(1,004,012 regions) was OOM-killed at 256G during soft-power. ",
            "This run continues and will resume from saved files if killed.")
}

joint_regions_file <- file.path(shared_dir, "Joint_Regions.txt")
joint_male_meth_file <- file.path(shared_dir, "males_Methylation_joint.rds")
joint_female_meth_file <- file.path(shared_dir, "females_Methylation_joint.rds")
need_joint <- !file.exists(joint_regions_file) ||
    !file.exists(joint_male_meth_file) ||
    !file.exists(joint_female_meth_file)

if (!file.exists(male_meth_file)) {
    message("[resume] Loading ", male_filtered)
    bs_m <- readRDS(male_filtered)
    getRegionMeth(regions_m, bs = bs_m, file = male_meth_file)
    rm(bs_m)
    gc()
}

# ---- Females: align to the male CpG universe --------------------------------

female_unfiltered <- file.path(female_dir, "Unfiltered_BSseq.rds")
female_filtered <- file.path(female_dir, "Filtered_BSseq.rds")
female_meth_file <- file.path(female_dir, "Region_Methylation.rds")

if (!file.exists(female_filtered)) {
    bs_f <- load_or_read_cpgs(col_females, female_unfiltered)
    message("[resume] Loading ", male_filtered)
    bs_m <- readRDS(male_filtered)
    message("[consensus] Female CpGs before alignment: ", nrow(bs_f))
    message("[consensus] Male filtered CpGs: ", nrow(bs_m))
    # BSseq is a RangedSummarizedExperiment, not a GRanges. subsetByOverlaps
    # is not exported from GenomicRanges, and its Vector method calls
    # overlapsAny, which has no method for this class. findOverlaps does.
    hits <- GenomicRanges::findOverlaps(bs_f, bs_m)
    bs_f <- bs_f[unique(S4Vectors::queryHits(hits)), ]
    message("[consensus] Female CpGs overlapping male CpGs: ", nrow(bs_f))
    rm(bs_m)
    if (!nrow(bs_f)) stop("No female CpGs overlap the male filtered CpG set.")
    message("[consensus] Filtering aligned female CpGs: cov=", cpg_cov,
            ", perSample=", cpg_perSample)
    bs_f <- filterCpGs(bs_f, cov = cpg_cov, perSample = cpg_perSample,
                       file = female_filtered)
    rm(bs_f)
    gc()
}

if (!file.exists(female_meth_file)) {
    message("[resume] Loading ", female_filtered)
    bs_f <- readRDS(female_filtered)
    getRegionMeth(regions_m, bs = bs_f, file = female_meth_file)
    rm(bs_f)
    gc()
}

# ---- Joint complete + SD filter ---------------------------------------------

if (need_joint) {
    message("[consensus] Loading pre-joint methylation for the shared-region filter")
    meth_m <- align_meth(readRDS(male_meth_file), rownames(col_males), "males")
    meth_f <- align_meth(readRDS(female_meth_file), rownames(col_females), "females")
    shared_ids <- intersect(rownames(meth_m), rownames(meth_f))
    message("[consensus] Regions with methylation in both sexes: ",
            length(shared_ids), " of ", nrow(regions_m), " male regions")
    meth_m <- meth_m[shared_ids, , drop = FALSE]
    meth_f <- meth_f[shared_ids, , drop = FALSE]
    complete <- stats::complete.cases(meth_m) & stats::complete.cases(meth_f)
    message("[consensus] Complete in both sexes: ", sum(complete),
            " of ", length(complete))
    sd_m <- apply(meth_m, 1, stats::sd)
    sd_f <- apply(meth_f, 1, stats::sd)
    sd_m[!complete] <- NA_real_
    sd_f[!complete] <- NA_real_
    pass_m <- !is.na(sd_m) & sd_m >= joint_meth_sd
    pass_f <- !is.na(sd_f) & sd_f >= joint_meth_sd
    pass <- if (joint_mode == "all") pass_m & pass_f else pass_m | pass_f
    message("[consensus] SD >= ", joint_meth_sd, " males: ", sum(pass_m, na.rm = TRUE),
            "; females: ", sum(pass_f, na.rm = TRUE),
            "; joint (", joint_mode, "): ", sum(pass, na.rm = TRUE))
    if (!any(pass)) {
        stop("No regions passed the joint SD filter (mode=", joint_mode,
             ", SD>=", joint_meth_sd, ").")
    }

    grDevices::png(file.path(shared_dir, "Joint_SD_Hist.png"),
                   width = 8, height = 4, units = "in", res = 150)
    graphics::par(mfrow = c(1, 2))
    graphics::hist(sd_m[complete], breaks = 80, main = "Male region SD",
                   xlab = "SD", col = "grey80")
    graphics::abline(v = joint_meth_sd, col = "red", lwd = 2)
    graphics::hist(sd_f[complete], breaks = 80, main = "Female region SD",
                   xlab = "SD", col = "grey80")
    graphics::abline(v = joint_meth_sd, col = "red", lwd = 2)
    grDevices::dev.off()

    pass_ids <- shared_ids[pass]
    id_m <- region_ids(regions_m)
    joint_regions <- regions_m[match(pass_ids, id_m), , drop = FALSE]
    if (anyNA(region_ids(joint_regions))) {
        stop("Joint region ids did not match the male region table.")
    }
    joint_regions$methSD_male <- sd_m[pass_ids]
    joint_regions$methSD_female <- sd_f[pass_ids]
    utils::write.table(joint_regions, file = joint_regions_file,
                       sep = "\t", quote = FALSE, row.names = FALSE)
    meth_m <- meth_m[pass_ids, , drop = FALSE]
    meth_f <- meth_f[pass_ids, , drop = FALSE]
    saveRDS(meth_m, joint_male_meth_file)
    saveRDS(meth_f, joint_female_meth_file)
    writeLines(c(
        paste("male_reference_regions:", nrow(regions_m)),
        paste("shared_methylation_rows:", length(shared_ids)),
        paste("complete_both:", sum(complete)),
        paste("sd_pass_male:", sum(pass_m, na.rm = TRUE)),
        paste("sd_pass_female:", sum(pass_f, na.rm = TRUE)),
        paste("joint_mode:", joint_mode),
        paste("joint_meth_sd:", joint_meth_sd),
        paste("joint_regions:", sum(pass))
    ), con = file.path(shared_dir, "Joint_Filter_Summary.txt"))
    rm(sd_m, sd_f, joint_regions)
    gc()
} else {
    message("[resume] Loading joint methylation matrices")
    meth_m <- readRDS(joint_male_meth_file)
    meth_f <- readRDS(joint_female_meth_file)
}
joint_regions <- read_table(joint_regions_file)
message("[consensus] Joint regions: ", nrow(joint_regions))
if (!identical(rownames(meth_m), rownames(meth_f))) {
    stop("Male and female joint methylation rows are not in the same order.")
}

# ---- Within-sex PC adjustment (v1) ------------------------------------------

adjust_one <- function(meth, dataset_dir, label) {
    adj_file <- file.path(dataset_dir, "Adjusted_Region_Methylation.rds")
    pc_file <- file.path(dataset_dir, "Top_Principal_Components.rds")
    if (file.exists(adj_file)) {
        message("[resume] Loading ", adj_file)
        return(readRDS(adj_file))
    }
    if (file.exists(pc_file)) {
        message("[resume] Loading ", pc_file)
        pcs <- readRDS(pc_file)
    } else {
        mod <- matrix(1, nrow = ncol(meth), ncol = 1)
        pcs <- getPCs(meth, mod = mod, file = pc_file)
    }
    message("[consensus] ", label, " surrogate PCs: ",
            paste(dim(pcs), collapse = " x "))
    adjustRegionMeth(meth, PCs = pcs, file = adj_file)
}

meth_adj_m <- adjust_one(meth_m, male_dir, "males")
meth_adj_f <- adjust_one(meth_f, female_dir, "females")
# adjustRegionMeth() returns samples x regions. Rows are sample ids and
# differ by sex; columns are the shared region ids.
if (anyNA(meth_adj_m) || anyNA(meth_adj_f)) {
    stop("Adjusted methylation contains missing values.")
}
if (!setequal(colnames(meth_adj_m), colnames(meth_adj_f))) {
    stop("Adjusted methylation regions differ between sexes: males ",
         ncol(meth_adj_m), ", females ", ncol(meth_adj_f),
         ", shared ", length(intersect(colnames(meth_adj_m), colnames(meth_adj_f))),
         ".")
}
if (!identical(colnames(meth_adj_m), colnames(meth_adj_f))) {
    message("[consensus] Reordering female adjusted regions to the male column order")
    meth_adj_f <- meth_adj_f[, colnames(meth_adj_m), drop = FALSE]
}
message("[consensus] Adjusted methylation: ", ncol(meth_adj_m),
        " regions; males ", nrow(meth_adj_m),
        " samples; females ", nrow(meth_adj_f), " samples")

# ---- Consensus soft power ---------------------------------------------------

sft_file <- function(dataset_dir) file.path(dataset_dir, "Soft_Power.rds")
sft_plot <- function(dataset_dir) file.path(dataset_dir, "Soft_Power_Plots.pdf")

run_sft <- function(meth_adj, dataset_dir, label) {
    out_file <- sft_file(dataset_dir)
    if (!file.exists(out_file)) {
        message("[consensus] Soft-power (", label, "), pearson, blockSize=",
                soft_block_size)
        sft <- getSoftPower(meth_adj, corType = "pearson",
                            powerVector = soft_power_vector,
                            blockSize = soft_block_size,
                            gcInterval = soft_block_size - 1L,
                            file = out_file)
    } else {
        message("[resume] Loading ", out_file)
        sft <- readRDS(out_file)
    }
    plot_file <- sft_plot(dataset_dir)
    if (!file.exists(plot_file)) plotSoftPower(sft, file = plot_file)
    message("[consensus] ", label, " soft-power auto-estimate: ",
            sft$powerEstimate)
    sft
}

sft_m <- run_sft(meth_adj_m, male_dir, "males")
sft_f <- run_sft(meth_adj_f, female_dir, "females")
power_choice <- choose_consensus_power(sft_m, sft_f, soft_power_cap, r2_cut)
chosen_power <- as.integer(power_choice$power)
message("[consensus] Consensus soft power: ", chosen_power)
message("[consensus] Power rule: ", power_choice$rule)
for (item in list(list(sft_m, "males"), list(sft_f, "females"))) {
    row <- fit_at(item[[1]], chosen_power)
    if (!is.null(row)) {
        message("[consensus] ", item[[2]], " at power ", chosen_power,
                ": SFT.R.sq=", round(row$SFT.R.sq, 3),
                ", slope=", round(row$slope, 3),
                ", mean.k=", round(row$mean.k., 1))
    }
}
writeLines(c(
    paste("chosen_power:", chosen_power),
    paste("rule:", power_choice$rule),
    paste("male_powerEstimate:", sft_m$powerEstimate),
    paste("female_powerEstimate:", sft_f$powerEstimate)
), con = file.path(shared_dir, "chosen_power.txt"))

# ---- Consensus modules ------------------------------------------------------

modules_file <- file.path(shared_dir, "Consensus_Modules.rds")
cache_dir <- file.path(shared_dir, "wgcna_cache")
# WGCNA writes one TOM file per sex per block and deletes them only after
# the network returns. On ~200k regions that is tens of GB, which filled the
# 21 GB home disk and killed the process with no R error. COMETHYL_TOM_DIR
# puts those files on a large filesystem.
tom_dir <- Sys.getenv("COMETHYL_TOM_DIR", unset = "")
if (!nzchar(tom_dir)) tom_dir <- cache_dir

if (!file.exists(modules_file)) {
    if (identical(tom_dir, cache_dir)) unlink(cache_dir, recursive = TRUE)
    dir.create(tom_dir, recursive = TRUE, showWarnings = FALSE)
    # Already samples x regions, which is what blockwiseConsensusModules expects.
    multi_expr <- list(
        males = list(data = meth_adj_m),
        females = list(data = meth_adj_f)
    )
    message("[consensus] blockwiseConsensusModules: nRegions=",
            ncol(multi_expr$males$data),
            ", males=", nrow(multi_expr$males$data),
            ", females=", nrow(multi_expr$females$data),
            ", power=", chosen_power)
    message("[consensus] TOM directory: ", tom_dir)
    consensus <- WGCNA::blockwiseConsensusModules(
        multiExpr = multi_expr,
        power = chosen_power,
        corType = "pearson",
        networkType = "signed",
        TOMType = "signed",
        deepSplit = module_deepSplit,
        minModuleSize = module_minSize,
        mergeCutHeight = module_mergeCutHeight,
        maxBlockSize = soft_block_size,
        networkCalibration = "single quantile",
        checkPower = FALSE,
        numericLabels = FALSE,
        nThreads = 1L,
        saveIndividualTOMs = FALSE,
        individualTOMFileNames = file.path(
            tom_dir, "individualTOM-Set%s-Block%b.RData"),
        saveConsensusTOMs = FALSE,
        consensusTOMFilePattern = file.path(
            tom_dir, "consensusTOM-block.%b.RData"),
        useDiskCache = TRUE,
        cacheDir = tom_dir,
        randomSeed = 54321L,
        verbose = 3
    )
    saveRDS(consensus, modules_file)
    unlink(cache_dir, recursive = TRUE)
    rm(multi_expr)
    gc()
} else {
    message("[resume] Loading ", modules_file)
    consensus <- readRDS(modules_file)
}

colors <- as.character(consensus$colors)
if (length(colors) != ncol(meth_adj_m)) {
    stop("Consensus module colors (", length(colors),
         ") do not match joint regions (", ncol(meth_adj_m), ").")
}
names(colors) <- colnames(meth_adj_m)
n_modules_total <- length(unique(colors))
n_modules_assigned <- sum(unique(colors) != "grey")
n_regions <- length(colors)
n_grey <- sum(colors == "grey")
message("[consensus] Modules (incl. grey): ", n_modules_total,
        "; assigned: ", n_modules_assigned)
message("[consensus] Regions assigned: ", n_regions - n_grey, " / ", n_regions,
        " (", round(100 * (n_regions - n_grey) / n_regions, 2), "%)")
if (n_modules_assigned < 2L) {
    stop("Fewer than 2 non-grey consensus modules.")
}

consensus_regions <- joint_regions
consensus_regions$module <- colors[region_ids(consensus_regions)]
if (anyNA(consensus_regions$module)) {
    stop("Module colors could not be aligned to Joint_Regions.txt.")
}
utils::write.table(consensus_regions,
                   file = file.path(shared_dir, "Consensus_Region_Assignments.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)
tryCatch({
    getModuleBED(consensus_regions,
                 file = file.path(shared_dir, "Modules.bed"))
}, error = function(err) {
    message("[consensus] getModuleBED failed: ", conditionMessage(err))
})

if (is.null(consensus$multiMEs$males$data) ||
    is.null(consensus$multiMEs$females$data)) {
    stop("Consensus modules have no multiMEs for males and females. ",
         "Component names: ",
         paste(names(consensus$multiMEs), collapse = ", "))
}
MEs_m <- me_colors(consensus$multiMEs$males$data)
MEs_f <- me_colors(consensus$multiMEs$females$data)
if (!identical(colnames(MEs_m), colnames(MEs_f))) {
    stop("Male and female module eigengene names differ.")
}

# ---- Per-sex diagnostics and exposure correlations --------------------------

tx_colors <- c(
    PBS = "#4C78A8",
    WF = "#F58518",
    HDM = "#54A24B",
    WFHDM = "#E45756"
)
trait_code <- setNames(seq_along(tx_levels) - 1L, tx_levels)
tx_traits_all <- c("Treatment", "Treatment_WF", "Treatment_HDM", "Treatment_WFHDM")

drop_grey_mes <- function(mes) {
    keep <- setdiff(colnames(mes), c("grey", "MEgrey"))
    if (!length(keep)) stop("No non-grey modules in MEs")
    mes[, keep, drop = FALSE]
}

analyze_sex <- function(label, dataset_dir, MEs, col_df, labels, meth, meth_adj) {
    message("[consensus] Downstream analysis: ", label)
    if (!setequal(rownames(MEs), rownames(col_df))) {
        stop(label, ": module-eigengene samples do not match colData")
    }
    MEs <- MEs[rownames(col_df), , drop = FALSE]
    # Unadjusted methylation is regions x samples. Adjusted methylation is
    # samples x regions.
    meth <- meth[, rownames(col_df), drop = FALSE]
    if (!setequal(rownames(meth_adj), rownames(col_df))) {
        stop(label, ": adjusted-methylation samples do not match colData")
    }
    meth_adj <- meth_adj[rownames(col_df), , drop = FALSE]
    MEs_nongrey <- drop_grey_mes(MEs)
    MEs_labeled <- MEs_nongrey
    rownames(MEs_labeled) <- sample_label_from_filename(rownames(MEs_nongrey))

    dendro_file <- file.path(dataset_dir, "Module_ME_Dendrogram.rds")
    if (!file.exists(dendro_file)) {
        module_dendro <- getDendro(MEs_nongrey, distance = "bicor")
        saveRDS(module_dendro, dendro_file)
    } else {
        module_dendro <- readRDS(dendro_file)
    }
    if (!plot_current(file.path(dataset_dir, "Module_ME_Dendrogram.pdf"))) {
        plotDendro(module_dendro, labelSize = 4, nBreaks = 5,
                   file = file.path(dataset_dir, "Module_ME_Dendrogram.pdf"))
    }
    if (!plot_current(file.path(dataset_dir, "Module_Correlation_Heatmap.pdf"))) {
        module_cor <- getCor(MEs_nongrey, corType = "bicor")
        plotHeatmap(module_cor, rowDendro = module_dendro, colDendro = module_dendro,
                    file = file.path(dataset_dir, "Module_Correlation_Heatmap.pdf"))
    }

    sample_dendro_file <- file.path(dataset_dir, "Sample_ME_Dendrogram.rds")
    if (!file.exists(sample_dendro_file)) {
        sample_dendro <- getDendro(MEs_labeled, transpose = TRUE, distance = "bicor")
        saveRDS(sample_dendro, sample_dendro_file)
    } else {
        sample_dendro <- readRDS(sample_dendro_file)
    }
    if (!plot_current(file.path(dataset_dir, "Sample_ME_Dendrogram.pdf"))) {
        plotDendro(sample_dendro, labelSize = 3, nBreaks = 5,
                   file = file.path(dataset_dir, "Sample_ME_Dendrogram.pdf"))
    }
    if (!plot_current(file.path(dataset_dir, "Sample_ME_Heatmap.pdf"))) {
        plotHeatmap(MEs_labeled, rowDendro = sample_dendro,
                    colDendro = module_dendro,
                    legend.title = "Module\nEigennode",
                    legend.position = c(0.37, 0.89),
                    file = file.path(dataset_dir, "Sample_ME_Heatmap.pdf"))
    }

    membership_file <- file.path(dataset_dir, "Module_Membership.txt")
    if (!file.exists(membership_file)) {
        membership <- WGCNA::signedKME(
            datExpr = meth_adj,
            datME = MEs_nongrey,
            corFnc = "bicor",
            corOptions = "use = 'p'"
        )
        utils::write.table(membership, file = membership_file,
                           sep = "\t", quote = FALSE, row.names = TRUE)
    }

    stats_file <- file.path(dataset_dir, "ME_Trait_Correlation_Stats.txt")
    if (!file.exists(stats_file)) {
        me_trait <- getMEtraitCor(MEs, colData = col_df, corType = "bicor",
                                  file = stats_file)
    } else {
        me_trait <- read_table(stats_file)
    }
    me_trait_plot <- me_trait[as.character(me_trait$module) != "grey", , drop = FALSE]
    trait_dendro_file <- file.path(dataset_dir, "Trait_Dendrogram.rds")
    if (!file.exists(trait_dendro_file)) {
        trait_dendro <- getCor(MEs_nongrey, y = col_df, corType = "bicor",
                               robustY = FALSE) %>%
            getDendro(transpose = TRUE)
        saveRDS(trait_dendro, trait_dendro_file)
    } else {
        trait_dendro <- readRDS(trait_dendro_file)
    }
    if (!plot_current(file.path(dataset_dir, "Trait_Dendrogram.pdf"))) {
        plotDendro(trait_dendro, labelSize = 3.5, expandY = c(0.65, 0.08),
                   file = file.path(dataset_dir, "Trait_Dendrogram.pdf"))
    }
    if (!plot_current(file.path(dataset_dir, "ME_Trait_Correlation_Heatmap.pdf"))) {
        plotMEtraitCor(me_trait_plot, moduleOrder = module_dendro$order,
                       traitOrder = trait_dendro$order,
                       file = file.path(dataset_dir, "ME_Trait_Correlation_Heatmap.pdf"))
    }

    tx_traits <- intersect(tx_traits_all, colnames(col_df))
    hit_rows <- lapply(tx_traits, function(tr) {
        hits <- me_trait[me_trait$trait == tr & me_trait$module != "grey", ,
                         drop = FALSE]
        if (!nrow(hits)) return(NULL)
        hits[which.min(hits$p), , drop = FALSE]
    })
    best_hits <- do.call(rbind, hit_rows)
    if (!is.null(best_hits) && nrow(best_hits)) {
        rownames(best_hits) <- NULL
        best_hits$sex <- label
        utils::write.table(best_hits,
                           file = file.path(dataset_dir, "Best_Treatment_Hits.txt"),
                           sep = "\t", quote = FALSE, row.names = FALSE)
        message("[consensus] ", label, " best exposure hits (non-grey, min p):")
        for (i in seq_len(nrow(best_hits))) {
            message(sprintf("  %-16s -> %-12s bicor=%+.3f  p=%.4g",
                            best_hits$trait[i], best_hits$module[i],
                            best_hits$bicor[i], best_hits$p[i]))
        }
    }

    tx_trait <- "Treatment"
    tx_module <- NULL
    if (!is.null(best_hits) && tx_trait %in% best_hits$trait) {
        tx_module <- best_hits$module[best_hits$trait == tx_trait][[1]]
    }
    # The covMin=15 run draws these only for significant modules, under
    # shared/modules. The default run still writes every module here.
    if (!sig_module_figures && !is.null(tx_module)) {
        dx_file <- file.path(dataset_dir,
                             paste0(tx_module, "_ME_Treatment_Dotplot.pdf"))
        if (!plot_current(dx_file)) {
            plotMEtraitDot(MEs[[tx_module]], trait = col_df[[tx_trait]],
                           traitCode = trait_code, colors = tx_colors,
                           xlab = "Treatment",
                           ylab = paste(tx_module, "Module Eigennode"),
                           file = dx_file)
        }
    }
    if (!sig_module_figures) {
        panel_dir <- file.path(dataset_dir, "module_panels")
        dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
        treatment_named <- col_df$Treatment
        names(treatment_named) <- rownames(col_df)
        old_wd <- getwd()
        on.exit(setwd(old_wd), add = TRUE)
        setwd(panel_dir)
        plot_all_module_panels(
            regions = consensus_regions,
            meth = meth,
            MEs = MEs,
            treatment = treatment_named,
            tx_levels = tx_levels,
            tx_colors = tx_colors
        )
        setwd(old_wd)
    }

    utils::write.csv(
        data.frame(Sample = rownames(col_df), col_df, check.names = FALSE),
        file = file.path(dataset_dir, "colData_used.csv"),
        row.names = FALSE
    )
    utils::write.csv(
        data.frame(Sample = rownames(labels), labels, check.names = FALSE),
        file = file.path(dataset_dir, "trait_labels.csv"),
        row.names = FALSE
    )
    list(me_trait = me_trait, best_hits = best_hits, tx_module = tx_module)
}

male_out <- analyze_sex("males", male_dir, MEs_m, col_males, labels_males,
                        meth_m, meth_adj_m)
female_out <- analyze_sex("females", female_dir, MEs_f, col_females,
                          labels_females, meth_f, meth_adj_f)

bind_hits <- function(hits, sex) {
    if (is.null(hits) || !nrow(hits)) return(NULL)
    if (!"sex" %in% colnames(hits)) hits$sex <- sex
    hits
}
best_both <- rbind(
    bind_hits(male_out$best_hits, "males"),
    bind_hits(female_out$best_hits, "females")
)
if (!is.null(best_both)) {
    utils::write.table(best_both,
                       file = file.path(shared_dir, "Best_Treatment_Hits_bySex.txt"),
                       sep = "\t", quote = FALSE, row.names = FALSE)
}
stats_both <- rbind(
    data.frame(sex = "males", male_out$me_trait, check.names = FALSE),
    data.frame(sex = "females", female_out$me_trait, check.names = FALSE)
)
utils::write.table(stats_both,
                   file = file.path(shared_dir, "ME_Trait_Correlation_Stats_bySex.txt"),
                   sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Significant modules: both-sex figures under shared/modules -------------

sig_note_lines <- "significant_pairs: not requested"
if (sig_module_figures) {
    module_dir <- file.path(shared_dir, "modules")
    dir.create(module_dir, recursive = TRUE, showWarnings = FALSE)
    stats_idx <- stats_both
    stats_idx$p <- as.numeric(stats_idx$p)
    stats_idx$bicor <- as.numeric(stats_idx$bicor)
    stats_idx$nObs <- as.integer(stats_idx$nObs)
    stats_idx$module <- as.character(stats_idx$module)
    stats_idx$trait <- as.character(stats_idx$trait)
    stats_idx$sex <- as.character(stats_idx$sex)
    lookup <- stats_idx
    rownames(lookup) <- paste(lookup$sex, lookup$module, lookup$trait, sep = "\t")

    sig <- stats_idx[stats_idx$module != "grey" &
                         !is.na(stats_idx$p) & stats_idx$p < sig_p_cut, ,
                     drop = FALSE]
    sig <- sig[order(sig$p, sig$sex, sig$module), , drop = FALSE]
    other_sex <- c(males = "females", females = "males")
    opposite_of <- function(sex, module, trait) {
        key <- paste(other_sex[[sex]], module, trait, sep = "\t")
        if (!key %in% rownames(lookup)) return(NULL)
        lookup[key, , drop = FALSE]
    }
    sig$opposite_sex <- other_sex[sig$sex]
    sig$opposite_nObs <- NA_integer_
    sig$opposite_bicor <- NA_real_
    sig$opposite_p <- NA_real_
    if (nrow(sig)) {
        for (i in seq_len(nrow(sig))) {
            opp <- opposite_of(sig$sex[i], sig$module[i], sig$trait[i])
            if (is.null(opp)) next
            sig$opposite_nObs[i] <- opp$nObs
            sig$opposite_bicor[i] <- opp$bicor
            sig$opposite_p[i] <- opp$p
        }
    }
    sig_out <- sig[, c("sex", "module", "trait", "nObs", "bicor", "p",
                       "opposite_sex", "opposite_nObs", "opposite_bicor",
                       "opposite_p"), drop = FALSE]
    utils::write.table(sig_out,
                       file = file.path(shared_dir, "Significant_ME_Trait_Pairs.txt"),
                       sep = "\t", quote = FALSE, row.names = FALSE)
    message("[consensus] Significant module-trait pairs (p < ", sig_p_cut, "): ",
            nrow(sig_out))

    sex_inputs <- list(
        males = list(MEs = MEs_m, col = col_males, meth = meth_m),
        females = list(MEs = MEs_f, col = col_females, meth = meth_f)
    )
    for (sx in names(sex_inputs)) {
        samples <- rownames(sex_inputs[[sx]]$col)
        sex_inputs[[sx]]$MEs <- sex_inputs[[sx]]$MEs[samples, , drop = FALSE]
        sex_inputs[[sx]]$meth <- sex_inputs[[sx]]$meth[, samples, drop = FALSE]
        tr <- sex_inputs[[sx]]$col$Treatment
        names(tr) <- samples
        sex_inputs[[sx]]$treatment <- tr
    }
    dot_spec <- function(trait) {
        if (identical(trait, "Treatment")) {
            return(list(code = trait_code, colors = tx_colors, xlab = "Treatment"))
        }
        label <- sub("^Treatment_", "", trait)
        code <- stats::setNames(c(0, 1), c(paste("not", label), label))
        fill <- if (label %in% names(tx_colors)) unname(tx_colors[[label]]) else "#E45756"
        colors <- stats::setNames(c("#B0B0B0", fill), names(code))
        list(code = code, colors = colors, xlab = trait)
    }
    plot_one_sex <- function(sx, module, trait) {
        inp <- sex_inputs[[sx]]
        if (!module %in% colnames(inp$MEs)) {
            stop(sx, " eigengenes have no module ", module)
        }
        panel <- file.path(module_dir, paste0(sx, "_", module, "_Module_Meth_ME_Panel.png"))
        dendro <- file.path(module_dir, paste0(sx, "_", module, "_Sample_Dendrogram_by_Meth.png"))
        if (!file.exists(panel)) {
            plot_module_meth_ME_panel(
                module, consensus_regions, inp$meth, inp$MEs, inp$treatment,
                tx_levels, tx_colors, file = panel
            )
        }
        if (!file.exists(dendro)) {
            plot_module_sample_dendro(
                module, consensus_regions, inp$meth, inp$treatment,
                tx_levels, tx_colors, file = dendro
            )
        }
        dot <- file.path(module_dir, paste0(sx, "_", module, "_", trait, "_ME_Dotplot.png"))
        if (!trait %in% colnames(inp$col)) {
            message("[consensus] ", sx, " has no ", trait, "; skip dotplot for ", module)
            return(invisible(NULL))
        }
        if (!file.exists(dot)) {
            spec <- dot_spec(trait)
            plotMEtraitDot(
                inp$MEs[[module]],
                trait = inp$col[[trait]],
                traitCode = spec$code,
                colors = spec$colors,
                xlab = spec$xlab,
                ylab = paste(module, "Module Eigennode"),
                file = dot
            )
        }
        invisible(dot)
    }
    plotted <- unique(sig_out[, c("sex", "module", "trait"), drop = FALSE])
    if (nrow(plotted)) {
        for (i in seq_len(nrow(plotted))) {
            mod <- plotted$module[i]
            tr <- plotted$trait[i]
            message("[consensus] Module figures: ", mod, " / ", tr)
            plot_one_sex(plotted$sex[i], mod, tr)
            plot_one_sex(other_sex[[plotted$sex[i]]], mod, tr)
        }
    }
    sig_note_lines <- c(
        paste0("significant_pairs_p<", sig_p_cut, ": ", nrow(sig_out)),
        paste("significant_pairs_file: shared/Significant_ME_Trait_Pairs.txt"),
        paste("module_figures: shared/modules"),
        if (nrow(sig_out)) {
            apply(sig_out, 1, function(row) {
                sprintf("  %s %s %s bicor=%+.3f p=%.4g | %s bicor=%s p=%s",
                        row[["sex"]], row[["module"]], row[["trait"]],
                        as.numeric(row[["bicor"]]), as.numeric(row[["p"]]),
                        row[["opposite_sex"]],
                        ifelse(is.na(as.numeric(row[["opposite_bicor"]])),
                               "NA", sprintf("%+.3f", as.numeric(row[["opposite_bicor"]]))),
                        ifelse(is.na(as.numeric(row[["opposite_p"]])),
                               "NA", sprintf("%.4g", as.numeric(row[["opposite_p"]]))))
            })
        } else {
            "  none"
        }
    )
}

# ---- Annotation / enrichment (mm10), opt-in ---------------------------------

run_enrichment <- identical(Sys.getenv("COMETHYL_RUN_ENRICHMENT", "0"), "1")
enrich_ontologies <- c(
    "GO Molecular Function",
    "GO Biological Process",
    "GO Cellular Component",
    "Mouse Phenotype"
)
if (run_enrichment) {
    interest <- unique(c(male_out$tx_module, female_out$tx_module,
                         "turquoise", "blue"))
    interest <- interest[!is.na(interest) & nzchar(interest)]
    interest <- intersect(interest, unique(as.character(consensus_regions$module)))
    interest <- setdiff(interest, "grey")
    enrich_dir <- file.path(shared_dir, "enrichment")
    dir.create(enrich_dir, recursive = TRUE, showWarnings = FALSE)
    if (!length(interest)) {
        message("[consensus] Enrichment requested but no modules to annotate")
    } else {
        message("[consensus] Annotation / enrichment (mm10, mouse ontologies): ",
                paste(interest, collapse = ", "))
        anno_file <- file.path(enrich_dir, "Annotated_Module_Regions.txt")
        if (!file.exists(anno_file)) {
            tryCatch({
                regions_anno <- annotateModule(consensus_regions, module = interest,
                                               genome = genome, file = anno_file)
                for (mod in interest) {
                    genes <- getGeneList(regions_anno, module = mod)
                    utils::write.table(
                        genes,
                        file = file.path(enrich_dir, paste0(mod, "_Gene_List.txt")),
                        quote = FALSE, sep = "\t", row.names = FALSE
                    )
                }
            }, error = function(err) {
                message("[consensus] Annotation failed: ", conditionMessage(err))
            })
        }
        for (mod in interest) {
            enrich_file <- file.path(enrich_dir, paste0(mod, "_Module_Enrichment.txt"))
            if (file.exists(enrich_file)) next
            tryCatch({
                enrich <- enrichModule(
                    consensus_regions, module = mod, genome = genome,
                    ontologies = enrich_ontologies,
                    adjMethod = "fdr",
                    pvalue_threshold = 0.01,
                    min_region_hits = 2L,
                    file = enrich_file
                )
                plotEnrichment(enrich, file = file.path(
                    enrich_dir, paste0(mod, "_Module_Enrichment_Plot.pdf")))
            }, error = function(err) {
                message("[consensus] Enrichment failed for ", mod, ": ",
                        conditionMessage(err))
            })
        }
    }
} else {
    message("[consensus] Skipping annotation / enrichment ",
            "(set COMETHYL_RUN_ENRICHMENT=1 to enable; genome=", genome, ")")
}

# ---- Notes ------------------------------------------------------------------

pct_assigned <- round(100 * (n_regions - n_grey) / n_regions, 2)
module_names <- colnames(MEs_m)
fmt_hits <- function(hits, sex) {
    if (is.null(hits) || !nrow(hits)) return(paste0("  ", sex, ": none"))
    apply(hits, 1, function(row) {
        sprintf("  %s %s: %s (bicor=%+.3f, p=%.4g)",
                sex, row[["trait"]], row[["module"]],
                as.numeric(row[["bicor"]]), as.numeric(row[["p"]]))
    })
}

writeLines(c(
    paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    "reference: males",
    "chromosomes: chr1-19",
    paste("samples_male:", nrow(col_males)),
    paste("samples_female:", nrow(col_females)),
    paste("traits_male:", paste(colnames(col_males), collapse = ", ")),
    paste("traits_female:", paste(colnames(col_females), collapse = ", ")),
    paste("genome:", genome),
    paste("cpg_filter: cov=", cpg_cov, ", perSample=", cpg_perSample, sep = ""),
    paste("reference_region_filter: covMin=", region_covMin,
          ", methSD=", ref_methSD, sep = ""),
    paste("joint_sd_mode:", joint_mode),
    paste("joint_meth_sd:", joint_meth_sd),
    paste("joint_regions:", n_regions),
    paste("soft_power_male_auto:", sft_m$powerEstimate),
    paste("soft_power_female_auto:", sft_f$powerEstimate),
    paste("soft_power_used:", chosen_power),
    paste("soft_power_rule:", power_choice$rule),
    paste0("module_params: deepSplit=", module_deepSplit,
           ", minModuleSize=", module_minSize,
           ", mergeCutHeight=", module_mergeCutHeight,
           ", corType=pearson, networkType=signed"),
    paste0("regions_assigned: ", n_regions - n_grey, " / ", n_regions,
           " (", pct_assigned, "%)"),
    paste("n_modules_assigned:", n_modules_assigned),
    paste("modules:", paste(module_names, collapse = ", ")),
    "best_exposure_hits (non-grey, min bicor p; PBS = reference):",
    fmt_hits(male_out$best_hits, "males"),
    fmt_hits(female_out$best_hits, "females"),
    sig_note_lines,
    paste("annotation_enrichment:",
          if (run_enrichment) "enabled (mm10, GO + Mouse Phenotype)" else "skipped")
), con = file.path(out_dir, "RUN_NOTES.txt"))

writeLines(c(
    paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    "reference: males",
    "chromosomes: chr1-19",
    paste("cpg_filter: cov=", cpg_cov, ", perSample=", cpg_perSample, sep = ""),
    paste("reference_region_filter: covMin=", region_covMin,
          ", methSD=", ref_methSD, sep = ""),
    paste("joint_sd_mode:", joint_mode),
    paste("joint_meth_sd:", joint_meth_sd),
    paste("joint_regions:", n_regions),
    paste("samples_male:", nrow(col_males)),
    paste("samples_female:", nrow(col_females)),
    paste("traits_male:", paste(colnames(col_males), collapse = ", ")),
    paste("traits_female:", paste(colnames(col_females), collapse = ", ")),
    "pc_adjustment: within-sex getPCs + adjustRegionMeth (v1)",
    paste("soft_power_used:", chosen_power),
    paste("soft_power_rule:", power_choice$rule),
    "network: pearson, signed",
    "me_trait: bicor",
    paste("deepSplit:", module_deepSplit),
    paste("minModuleSize:", module_minSize),
    paste("mergeCutHeight:", module_mergeCutHeight),
    paste("maxBlockSize:", soft_block_size),
    paste("n_modules_assigned:", n_modules_assigned),
    paste0("regions_assigned: ", n_regions - n_grey, " / ", n_regions,
           " (", pct_assigned, "%)"),
    paste("genome:", genome),
    "status: finished"
), con = file.path(out_dir, "PARAMS.txt"))

utils::capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))

pdfs <- list.files(out_dir, pattern = "\\.pdf$", recursive = TRUE,
                   full.names = TRUE)
pdfs <- pdfs[!grepl("/module_panels/", pdfs)]
for (pdf in pdfs) ensure_png(pdf)

message("[consensus] Done. See ", file.path(out_dir, "RUN_NOTES.txt"))
