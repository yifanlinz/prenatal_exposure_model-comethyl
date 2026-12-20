#!/usr/bin/env Rscript
# For modules with nominal ME–trait p < threshold vs Sex or Treatment traits,
# ensure the four module-specific figures:
#   1) Sex_M scatterplot
#   2) Treatment (ordinal) dotplot
#   3) Relative-meth + ME panel
#   4) Sample dendrogram (cor on relative meth)
#
# Default run folder: run_minSize100_deepSplit2 under COMETHYL_OUT.
#
#   COMETHYL_PLOT_RUN=run_minSize100_deepSplit2 \
#   COMETHYL_SIG_P=0.05 \
#     Rscript 02_prelim/plot_sig_module_figures.R

lib <- Sys.getenv("COMETHYL_LIB", unset = "")
if (!nzchar(lib)) {
    stop("COMETHYL_LIB is empty")
}
.libPaths(c(lib, .libPaths()))

suppressPackageStartupMessages({
    library(comethyl)
})

scripts_dir <- Sys.getenv("COMETHYL_SCRIPTS", unset = "")
if (!nzchar(scripts_dir)) {
    file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (length(file_arg)) {
        scripts_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[[1]])))
    } else {
        scripts_dir <- getwd()
    }
}
source(file.path(scripts_dir, "plot_module_panels.R"))

results_root <- Sys.getenv(
    "COMETHYL_OUT",
    unset = "/home/yfzlin/prenatal_exposure_model-comethyl/work/02_prelim/results"
)
run_name <- Sys.getenv("COMETHYL_PLOT_RUN", unset = "run_minSize100_deepSplit2")
run_dir <- file.path(results_root, run_name)
p_cut <- as.numeric(Sys.getenv("COMETHYL_SIG_P", unset = "0.05"))
sample_info_path <- Sys.getenv(
    "COMETHYL_SAMPLE_INFO",
    unset = file.path(scripts_dir, "sample_info.csv")
)
overwrite <- identical(Sys.getenv("COMETHYL_OVERWRITE_PLOTS", "0"), "1")

if (!dir.exists(run_dir)) stop("Run folder missing: ", run_dir)
if (!file.exists(sample_info_path)) stop("Missing sample info: ", sample_info_path)

setwd(run_dir)
message("[sig-plots] run: ", run_dir)
message("[sig-plots] p < ", p_cut)

ensure_png <- function(pdf_file, dpi = 150) {
    if (grepl("Run_Summary\\.pdf$", pdf_file)) return(invisible(NULL))
    if (!grepl("\\.pdf$", pdf_file, ignore.case = TRUE) || !file.exists(pdf_file)) {
        return(invisible(NULL))
    }
    pdftoppm <- Sys.which("pdftoppm")
    if (!nzchar(pdftoppm)) {
        message("[sig-plots] pdftoppm not found; skip PNG for ", basename(pdf_file))
        return(invisible(NULL))
    }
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
    if (length(pngs)) unlink(pngs)
    message("[sig-plots] PNG ", basename(pdf_file))
    status <- system2(pdftoppm, c("-png", "-r", as.character(dpi), pdf_file, stem))
    pages <- list.files(dir, pattern = paste0("^", stem_re, "-[0-9]+\\.png$"),
                        full.names = TRUE)
    if (length(pages) == 1L) file.rename(pages, paste0(stem, ".png"))
    if (length(list.files(dir, pattern = paste0("^", stem_re, "(-[0-9]+)?\\.png$")))) {
        unlink(pdf_file)
    }
    invisible(status)
}

plot_saved <- function(path) {
    png <- sub("\\.pdf$", ".png", path, ignore.case = TRUE)
    if (!overwrite && (file.exists(png) || file.exists(path))) {
        message("[resume] Keeping ", if (file.exists(png)) png else path)
        TRUE
    } else {
        FALSE
    }
}

# ---- Load association table; pick significant modules -----------------------
stats_file <- "ME_Trait_Correlation_Stats.txt"
if (!file.exists(stats_file)) stop("Missing ", stats_file)
MEtraitCor <- utils::read.delim(stats_file, check.names = FALSE)

trait_keep <- c(
    "Sex_M",
    "Treatment", "Treatment_WF", "Treatment_HDM", "Treatment_WFHDM"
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
modules <- unique(as.character(sig$module))
message("[sig-plots] Significant modules (", length(modules), "): ",
        paste(modules, collapse = ", "))

utils::write.table(
    sig,
    file = "Significant_Module_Associations.txt",
    sep = "\t", quote = FALSE, row.names = FALSE
)

# ---- Sample / trait tables --------------------------------------------------
sample_meta <- utils::read.csv(sample_info_path, check.names = FALSE,
                               stringsAsFactors = FALSE)
tx_levels <- c("PBS", "WF", "HDM", "WFHDM")
filename_to_label <- setNames(sample_meta$Label, sample_meta$filename)
sample_label_from_filename <<- function(x) {
    labs <- unname(filename_to_label[as.character(x)])
    missing <- is.na(labs)
    if (any(missing)) {
        labs[missing] <- sub("_bismark.*$", "", as.character(x)[missing])
    }
    labs
}

colData <- utils::read.csv("colData_used.csv", check.names = FALSE,
                           stringsAsFactors = FALSE, row.names = 1)
# Align to ME rownames if Sample column was written instead
if (!"Sex_M" %in% colnames(colData) && file.exists("colData_used.csv")) {
    stop("colData_used.csv lacks Sex_M")
}

modules_obj <- readRDS("Modules.rds")
MEs <- modules_obj$MEs
regions <- modules_obj$regions
missing_me <- setdiff(modules, colnames(MEs))
if (length(missing_me)) {
    stop("Modules missing from MEs: ", paste(missing_me, collapse = ", "))
}

# Region methylation for panels / dendros (only if needed)
need_meth <- any(vapply(modules, function(mod) {
    !file.exists(paste0(mod, "_Module_Meth_ME_Panel.png")) ||
        !file.exists(paste0(mod, "_Sample_Dendrogram_by_Meth.png")) ||
        overwrite
}, logical(1)))
meth <- NULL
if (need_meth) {
    meth_path <- file.path(results_root, "Region_Methylation.rds")
    if (!file.exists(meth_path)) {
        meth_path <- "Region_Methylation.rds"
    }
    if (!file.exists(meth_path)) {
        stop("Need Region_Methylation.rds for missing meth/dendro panels")
    }
    message("[sig-plots] Loading ", meth_path)
    meth <- readRDS(meth_path)
}

tx_colors <- c(
    PBS = "#4C78A8",
    WF = "#F58518",
    HDM = "#54A24B",
    WFHDM = "#E45756"
)
trait_code <- setNames(seq_along(tx_levels) - 1L, tx_levels)

treatment_named <- colData$Treatment
names(treatment_named) <- rownames(colData)

# Collect figure paths for a curated subfolder index
bundle_dir <- "sig_trait_module_figures"
dir.create(bundle_dir, showWarnings = FALSE)

link_or_copy <- function(src, dest) {
    if (!file.exists(src)) return(FALSE)
    if (file.exists(dest)) unlink(dest)
    ok <- suppressWarnings(file.symlink(
        normalizePath(src, winslash = "/", mustWork = TRUE), dest
    ))
    if (!isTRUE(ok) && !file.exists(dest)) {
        file.copy(src, dest, overwrite = TRUE)
    }
    file.exists(dest)
}

for (mod in modules) {
    message("[sig-plots] ---- ", mod, " ----")
    hits <- sig[sig$module == mod, , drop = FALSE]
    for (i in seq_len(nrow(hits))) {
        message(sprintf("  %s  bicor=%+.3f  p=%.4g",
                        hits$trait[i], hits$bicor[i], hits$p[i]))
    }

    # 1) Sex scatter
    sex_file <- paste0(mod, "_ME_Sex_M_Scatterplot.pdf")
    if (!plot_saved(sex_file)) {
        if (!"Sex_M" %in% colnames(colData)) {
            message("[sig-plots] No Sex_M in colData; skip scatter for ", mod)
        } else {
            plotMEtraitScatter(
                MEs[[mod]],
                trait = colData$Sex_M,
                xlab = "Sex_M (0=F, 1=M)",
                ylab = paste(mod, "Module Eigennode"),
                file = sex_file
            )
        }
    }
    ensure_png(sex_file)

    # 2) Treatment ordinal dotplot
    dx_file <- paste0(mod, "_ME_Treatment_Dotplot.pdf")
    if (!plot_saved(dx_file)) {
        if (!"Treatment" %in% colnames(colData)) {
            message("[sig-plots] No Treatment in colData; skip dotplot for ", mod)
        } else {
            plotMEtraitDot(
                MEs[[mod]],
                trait = colData$Treatment,
                traitCode = trait_code,
                colors = tx_colors,
                xlab = "Treatment",
                ylab = paste(mod, "Module Eigennode"),
                file = dx_file
            )
        }
    }
    ensure_png(dx_file)

    # 3–4) Meth/ME panel + sample dendrogram
    panel <- paste0(mod, "_Module_Meth_ME_Panel.png")
    dendro <- paste0(mod, "_Sample_Dendrogram_by_Meth.png")
    if (!is.null(meth) && (overwrite || !file.exists(panel))) {
        tryCatch(
            plot_module_meth_ME_panel(
                mod, regions, meth, MEs, treatment_named,
                tx_levels, tx_colors, file = panel
            ),
            error = function(e) {
                message("[sig-plots] panel failed for ", mod, ": ",
                        conditionMessage(e))
            }
        )
    } else if (file.exists(panel)) {
        message("[resume] Keeping ", panel)
    }
    if (!is.null(meth) && (overwrite || !file.exists(dendro))) {
        tryCatch(
            plot_module_sample_dendro(
                mod, regions, meth, treatment_named,
                tx_levels, tx_colors, file = dendro
            ),
            error = function(e) {
                message("[sig-plots] dendro failed for ", mod, ": ",
                        conditionMessage(e))
            }
        )
    } else if (file.exists(dendro)) {
        message("[resume] Keeping ", dendro)
    }

    # Bundle copies/links for browsing
    for (f in c(sex_file, dx_file, panel, dendro)) {
        png <- if (grepl("\\.pdf$", f, ignore.case = TRUE)) {
            sub("\\.pdf$", ".png", f, ignore.case = TRUE)
        } else {
            f
        }
        src <- if (file.exists(png)) png else if (file.exists(f)) f else NA_character_
        if (is.na(src)) next
        link_or_copy(src, file.path(bundle_dir, basename(src)))
    }
}

# Index of what was bundled
index <- data.frame(
    module = modules,
    n_sig_traits = vapply(modules, function(m) sum(sig$module == m), integer(1)),
    sig_traits = vapply(modules, function(m) {
        paste(sig$trait[sig$module == m], collapse = ",")
    }, character(1)),
    min_p = vapply(modules, function(m) min(sig$p[sig$module == m]), numeric(1)),
    stringsAsFactors = FALSE
)
index <- index[order(index$min_p), , drop = FALSE]
utils::write.table(
    index,
    file = file.path(bundle_dir, "INDEX.txt"),
    sep = "\t", quote = FALSE, row.names = FALSE
)
file.copy("Significant_Module_Associations.txt",
          file.path(bundle_dir, "Significant_Module_Associations.txt"),
          overwrite = TRUE)

message("[sig-plots] Done. Associations: Significant_Module_Associations.txt")
message("[sig-plots] Bundled figures: ", normalizePath(bundle_dir))
message("[sig-plots] Modules: ", paste(index$module, collapse = ", "))
