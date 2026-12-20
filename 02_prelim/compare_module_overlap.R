#!/usr/bin/env Rscript
# Compare module region membership: pearson vs bicor scenario A.
#
# Outputs under work/02_prelim/results/pearson_vs_bicor/:
#   Module_Overlap_Counts.txt / .png   — region intersection counts
#   Module_Overlap_Jaccard.txt / .png  — Jaccard index heatmap
#   Module_Overlap_BestMatches.txt          — best bicor match per pearson module
#   Module_Sizes_Comparison.txt             — sizes + assigned %
#
#   Rscript --vanilla 02_prelim/compare_module_overlap.R

lib <- Sys.getenv("COMETHYL_LIB", unset = "")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))

suppressPackageStartupMessages({
    library(ggplot2)
    library(scales)
})

results_root <- Sys.getenv(
    "COMETHYL_OUT",
    unset = "/home/yfzlin/prenatal_exposure_model-comethyl/work/02_prelim/results"
)
pear_dir <- file.path(results_root, "run_minSize100_deepSplit1")
bicor_dir <- file.path(results_root, "run_minSize100_deepSplit1_bicor")
out_dir <- file.path(results_root, "pearson_vs_bicor")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pear <- readRDS(file.path(pear_dir, "Modules.rds"))
bicor <- readRDS(file.path(bicor_dir, "Modules.rds"))

# Align on RegionID
pr <- pear$regions
br <- bicor$regions
stopifnot(all(c("RegionID", "module") %in% names(pr)))
stopifnot(all(c("RegionID", "module") %in% names(br)))
if (!identical(as.character(pr$RegionID), as.character(br$RegionID))) {
    m <- match(as.character(pr$RegionID), as.character(br$RegionID))
    if (anyNA(m)) stop("RegionID sets differ between pearson and bicor Modules.rds")
    br <- br[m, , drop = FALSE]
}

pc <- as.character(pr$module)
bc <- as.character(br$module)
n_total <- length(pc)

# Module size table
size_df <- function(cols, method) {
    tab <- table(cols)
    data.frame(
        method = method,
        module = names(tab),
        n_regions = as.integer(tab),
        pct_of_all = as.numeric(tab) / n_total * 100,
        stringsAsFactors = FALSE
    )
}
sizes <- rbind(size_df(pc, "pearson"), size_df(bc, "bicor"))
sizes <- sizes[order(sizes$method, -sizes$n_regions), ]
utils::write.table(sizes, file = file.path(out_dir, "Module_Sizes_Comparison.txt"),
                   sep = "\t", quote = FALSE, row.names = FALSE)

assigned_summary <- data.frame(
    method = c("pearson", "bicor"),
    n_total = n_total,
    n_assigned = c(sum(pc != "grey"), sum(bc != "grey")),
    pct_assigned = c(
        100 * mean(pc != "grey"),
        100 * mean(bc != "grey")
    ),
    n_modules_assigned = c(
        length(setdiff(unique(pc), "grey")),
        length(setdiff(unique(bc), "grey"))
    ),
    stringsAsFactors = FALSE
)
utils::write.table(assigned_summary,
                   file = file.path(out_dir, "Assigned_Pct_Comparison.txt"),
                   sep = "\t", quote = FALSE, row.names = FALSE)

# Ordered module labels: non-grey by size, grey last
order_mods <- function(cols) {
    tab <- sort(table(cols[cols != "grey"]), decreasing = TRUE)
    c(names(tab), "grey")
}
pmod <- order_mods(pc)
bmod <- order_mods(bc)

# Intersection counts + Jaccard
count_mat <- matrix(0L, nrow = length(pmod), ncol = length(bmod),
                    dimnames = list(pearson = pmod, bicor = bmod))
jaccard_mat <- matrix(0, nrow = length(pmod), ncol = length(bmod),
                      dimnames = list(pearson = pmod, bicor = bmod))
for (i in seq_along(pmod)) {
    set_p <- which(pc == pmod[[i]])
    for (j in seq_along(bmod)) {
        set_b <- which(bc == bmod[[j]])
        inter <- length(intersect(set_p, set_b))
        uni <- length(union(set_p, set_b))
        count_mat[i, j] <- inter
        jaccard_mat[i, j] <- if (uni == 0L) 0 else inter / uni
    }
}

# Long tables
counts_df <- as.data.frame(as.table(count_mat), stringsAsFactors = FALSE)
names(counts_df) <- c("pearson_module", "bicor_module", "n_overlap")
utils::write.table(counts_df, file = file.path(out_dir, "Module_Overlap_Counts.txt"),
                   sep = "\t", quote = FALSE, row.names = FALSE)

jac_df <- as.data.frame(as.table(jaccard_mat), stringsAsFactors = FALSE)
names(jac_df) <- c("pearson_module", "bicor_module", "jaccard")
utils::write.table(jac_df, file = file.path(out_dir, "Module_Overlap_Jaccard.txt"),
                   sep = "\t", quote = FALSE, row.names = FALSE)

# Best matches (non-grey only)
best_rows <- list()
for (pm in setdiff(pmod, "grey")) {
    row <- jaccard_mat[pm, setdiff(bmod, "grey"), drop = FALSE]
    j <- which.max(row)
    bm <- colnames(row)[[j]]
    best_rows[[pm]] <- data.frame(
        pearson_module = pm,
        pearson_n = sum(pc == pm),
        bicor_module = bm,
        bicor_n = sum(bc == bm),
        n_overlap = count_mat[pm, bm],
        jaccard = as.numeric(row[[j]]),
        stringsAsFactors = FALSE
    )
}
best <- do.call(rbind, best_rows)
best <- best[order(-best$jaccard), ]
utils::write.table(best, file = file.path(out_dir, "Module_Overlap_BestMatches.txt"),
                   sep = "\t", quote = FALSE, row.names = FALSE)

# Also both-assigned / grey flip summary
agree_exact <- mean(pc == bc)
both_grey <- mean(pc == "grey" & bc == "grey")
both_ass <- mean(pc != "grey" & bc != "grey")
flip <- mean((pc == "grey") != (bc == "grey"))
summary_lines <- c(
    paste0("n_regions: ", n_total),
    paste0("exact_color_match: ", signif(100 * agree_exact, 4), "%"),
    paste0("both_grey: ", signif(100 * both_grey, 4), "%"),
    paste0("both_assigned: ", signif(100 * both_ass, 4), "%"),
    paste0("grey_assigned_flip: ", signif(100 * flip, 4), "%"),
    paste0("pearson_assigned: ", assigned_summary$n_assigned[1], " (",
           signif(assigned_summary$pct_assigned[1], 4), "%)"),
    paste0("bicor_assigned: ", assigned_summary$n_assigned[2], " (",
           signif(assigned_summary$pct_assigned[2], 4), "%)"),
    paste0("max_jaccard_nongrey: ", signif(max(best$jaccard), 4),
           " (", best$pearson_module[1], " -> ", best$bicor_module[1], ")")
)
writeLines(summary_lines, con = file.path(out_dir, "Module_Overlap_Summary.txt"))

# ---- Heatmaps ----
plot_heatmap <- function(df, value_col, file, title, legend_title,
                         trans = "identity", mid = NULL) {
    df$pearson_module <- factor(df$pearson_module, levels = rev(pmod))
    df$bicor_module <- factor(df$bicor_module, levels = bmod)
    # Label cells: show value when meaningful
    if (value_col == "jaccard") {
        df$label <- ifelse(df[[value_col]] >= 0.01,
                           sprintf("%.2f", df[[value_col]]), "")
    } else {
        df$label <- ifelse(df[[value_col]] > 0, as.character(df[[value_col]]), "")
    }

    p <- ggplot(df, aes(x = bicor_module, y = pearson_module, fill = .data[[value_col]])) +
        geom_tile(color = "white", linewidth = 0.3) +
        geom_text(aes(label = label), size = 2.8) +
        labs(title = title, x = "Bicor module", y = "Pearson module",
             fill = legend_title) +
        theme_bw(base_size = 12) +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1),
            panel.grid = element_blank(),
            plot.title = element_text(face = "bold", size = 12)
        )
    if (identical(trans, "log1p")) {
        p <- p + scale_fill_gradient(
            low = "#F7FBFF", high = "#08306B",
            trans = "log1p",
            breaks = c(0, 1, 10, 100, 1000, 10000, 40000)
        )
    } else if (!is.null(mid)) {
        p <- p + scale_fill_gradient2(
            low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
            midpoint = mid, limits = c(0, max(df[[value_col]], na.rm = TRUE))
        )
    } else {
        p <- p + scale_fill_gradient(
            low = "#FFFFCC", high = "#800026",
            limits = c(0, max(1e-6, max(df[[value_col]], na.rm = TRUE)))
        )
    }
    out <- if (grepl("\\.pdf$", file, ignore.case = TRUE)) {
        sub("\\.pdf$", ".png", file, ignore.case = TRUE)
    } else {
        file
    }
    ggsave(out, p, width = 7.5, height = 6.5, units = "in", dpi = 150)
    invisible(p)
}

plot_heatmap(
    counts_df, "n_overlap",
    file.path(out_dir, "Module_Overlap_Counts_Heatmap.pdf"),
    "Region overlap counts (pearson × bicor)",
    "n regions\n(overlap)",
    trans = "log1p"
)

plot_heatmap(
    jac_df, "jaccard",
    file.path(out_dir, "Module_Overlap_Jaccard_Heatmap.pdf"),
    "Jaccard index of module region sets",
    "Jaccard",
    mid = NULL
)

# Non-grey-only Jaccard (cleaner view)
jac_ng <- jac_df[jac_df$pearson_module != "grey" & jac_df$bicor_module != "grey", ]
pmod_ng <- setdiff(pmod, "grey")
bmod_ng <- setdiff(bmod, "grey")
jac_ng$pearson_module <- factor(jac_ng$pearson_module, levels = rev(pmod_ng))
jac_ng$bicor_module <- factor(jac_ng$bicor_module, levels = bmod_ng)
jac_ng$label <- ifelse(jac_ng$jaccard >= 0.005, sprintf("%.3f", jac_ng$jaccard), "")

p_ng <- ggplot(jac_ng, aes(x = bicor_module, y = pearson_module, fill = jaccard)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = label), size = 3) +
    scale_fill_gradient(low = "#FFFFCC", high = "#800026",
                        limits = c(0, max(0.05, max(jac_ng$jaccard)))) +
    labs(
        title = "Jaccard index (non-grey modules only)",
        subtitle = "Same color name ≠ same regions; values are typically near 0",
        x = "Bicor module", y = "Pearson module", fill = "Jaccard"
    ) +
    theme_bw(base_size = 12) +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(),
        plot.title = element_text(face = "bold", size = 12)
    )
ggsave(file.path(out_dir, "Module_Overlap_Jaccard_nongrey_Heatmap.png"),
       p_ng, width = 7, height = 6, units = "in", dpi = 150)

message("[compare] Wrote outputs to ", out_dir)
message(paste(summary_lines, collapse = "\n"))
