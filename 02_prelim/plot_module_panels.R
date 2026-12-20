# Per-module panels for comethyl prelim:
#   1) Relative methylation heatmap + eigennode bars (samples ordered by
#      Treatment PBS→WF→HDM→WFHDM, and within exposure by ME ascending)
#   2) Sample dendrogram from correlation distance on relative methylation
#
# Sourced by run_cpg_cluster.R

suppressPackageStartupMessages({
    library(ggplot2)
    library(scales)
})

# Drop grey ME columns for cross-module plots / dendrograms.
drop_grey_MEs <- function(MEs) {
    keep <- setdiff(colnames(MEs), c("grey", "MEgrey"))
    if (!length(keep)) stop("No non-grey modules in MEs")
    MEs[, keep, drop = FALSE]
}

# Sample order: Treatment levels 0..3 (PBS→WF→HDM→WFHDM), then ME small→large.
order_samples_by_treatment_ME <- function(treatment, me, tx_levels) {
    tr <- as.numeric(treatment)
    if (anyNA(tr)) stop("NA Treatment values when ordering samples")
    order(tr, me, decreasing = FALSE)
}

# Relative methylation (%) = 100 * beta, row-mean centered.
relative_meth_matrix <- function(module, regions, meth) {
    rid <- as.character(regions$RegionID[as.character(regions$module) == module])
    if (!length(rid)) stop("No regions for module ", module)
    mat <- as.matrix(meth[rid, , drop = FALSE])
    mat <- mat * 100
    rm <- rowMeans(mat, na.rm = TRUE)
    mat <- mat - rm
    mat
}

plot_module_meth_ME_panel <- function(module, regions, meth, MEs, treatment,
                                      tx_levels, tx_colors,
                                      file = paste0(module, "_Module_Meth_ME_Panel.png"),
                                      width = 10, height = 5.5,
                                      heatmapColors = WGCNA::blueWhiteRed(100, gamma = 0.3),
                                      verbose = TRUE) {
    if (verbose) {
        message("[plot] ", module, " relative-meth heatmap + ME bars -> ", file)
    }
    mat <- relative_meth_matrix(module, regions, meth)
    me <- as.numeric(MEs[[module]])
    names(me) <- rownames(MEs)
    # Align treatment to meth columns
    sample_ids <- colnames(mat)
    me <- me[sample_ids]
    tr <- treatment[match(sample_ids, names(treatment))]
    if (anyNA(tr)) {
        # treatment may be unnamed parallel to MEs rownames
        if (is.null(names(treatment)) && length(treatment) == nrow(MEs)) {
            names(treatment) <- rownames(MEs)
            tr <- treatment[sample_ids]
        }
    }
    if (anyNA(tr) || anyNA(me)) {
        stop("Could not align Treatment / ME to methylation samples for ", module)
    }

    ord <- order_samples_by_treatment_ME(tr, me, tx_levels)
    mat <- mat[, ord, drop = FALSE]
    me <- me[ord]
    tr <- tr[ord]
    sample_ids <- colnames(mat)
    labels <- sample_label_from_filename(sample_ids)

    # Heatmap data
    heat_df <- as.data.frame(mat, check.names = FALSE)
    heat_df$RegionID <- rownames(mat)
    heat_df <- tidyr::pivot_longer(
        heat_df, cols = -RegionID, names_to = "Sample", values_to = "rel_meth"
    )
    heat_df$Sample <- factor(as.character(heat_df$Sample), levels = sample_ids)
    heat_df$RegionID <- factor(as.character(heat_df$RegionID),
                               levels = rev(rownames(mat)))
    lim <- max(abs(heat_df$rel_meth), na.rm = TRUE)
    if (!is.finite(lim) || lim == 0) lim <- 1

    p_heat <- ggplot(heat_df, aes(x = Sample, y = RegionID, fill = rel_meth)) +
        geom_tile() +
        scale_fill_gradientn(
            "Relative\nMethylation (%)",
            colors = heatmapColors,
            limits = c(-lim, lim)
        ) +
        theme_bw(base_size = 11) +
        theme(
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank(),
            axis.text.y = element_blank(),
            axis.ticks.y = element_blank(),
            axis.title = element_blank(),
            panel.grid = element_blank(),
            legend.position = "right",
            plot.margin = margin(4, 8, 0, 8)
        )

    # Treatment strip
    tr_lab <- tx_levels[as.integer(tr) + 1L]
    strip_df <- data.frame(
        Sample = factor(sample_ids, levels = sample_ids),
        Treatment = factor(tr_lab, levels = tx_levels),
        y = 1,
        stringsAsFactors = FALSE
    )
    p_strip <- ggplot(strip_df, aes(x = Sample, y = y, fill = Treatment)) +
        geom_tile() +
        scale_fill_manual(values = tx_colors, breaks = names(tx_colors)) +
        theme_void() +
        theme(
            legend.position = "right",
            plot.margin = margin(0, 8, 0, 8)
        )

    # ME bars (module color, WGCNA-style)
    bar_df <- data.frame(
        Sample = factor(sample_ids, levels = sample_ids),
        ME = me,
        label = labels,
        stringsAsFactors = FALSE
    )
    bar_fill <- tryCatch({
        grDevices::col2rgb(module)
        module
    }, error = function(e) "#555555")

    p_bar <- ggplot(bar_df, aes(x = Sample, y = ME)) +
        geom_col(width = 0.9, fill = bar_fill, color = NA) +
        geom_hline(yintercept = 0, linewidth = 0.3) +
        scale_x_discrete(labels = labels) +
        labs(y = paste(module, "eigennode"), x = NULL) +
        theme_bw(base_size = 11) +
        theme(
            axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7),
            panel.grid.major.x = element_blank(),
            panel.grid.minor = element_blank(),
            plot.margin = margin(0, 8, 4, 8)
        )

    gg <- cowplot::plot_grid(
        p_heat, p_strip, p_bar,
        ncol = 1, align = "v", axis = "lr",
        rel_heights = c(1, 0.08, 0.45)
    )
    ggplot2::ggsave(file, gg, width = width, height = height, units = "in", dpi = 150)
    invisible(gg)
}

plot_module_sample_dendro <- function(module, regions, meth, treatment,
                                      tx_levels, tx_colors,
                                      file = paste0(module, "_Sample_Dendrogram_by_Meth.png"),
                                      width = 8, height = 4.5,
                                      verbose = TRUE) {
    if (verbose) {
        message("[plot] ", module, " sample dendrogram (cor on relative meth) -> ", file)
    }
    mat <- relative_meth_matrix(module, regions, meth)
    sample_ids <- colnames(mat)
    tr <- treatment[match(sample_ids, names(treatment))]
    if (anyNA(tr) && is.null(names(treatment)) && length(treatment) == length(sample_ids)) {
        names(treatment) <- sample_ids
        tr <- treatment
    }
    if (anyNA(tr)) stop("Could not align Treatment to samples for ", module)

    # Correlation distance between samples
    cormat <- stats::cor(mat, use = "pairwise.complete.obs")
    cormat[!is.finite(cormat)] <- 0
    d <- stats::as.dist(1 - cormat)
    hc <- stats::hclust(d, method = "average")

    labels <- sample_label_from_filename(hc$labels)
    tr_lab <- tx_levels[as.integer(tr[hc$labels]) + 1L]
    leaf_cols <- unname(tx_colors[tr_lab])
    leaf_cols[is.na(leaf_cols)] <- "grey40"

    grDevices::png(file, width = width, height = height, units = "in", res = 150)
    on.exit(grDevices::dev.off(), add = TRUE)
    op <- graphics::par(mar = c(6, 4, 3, 1))
    on.exit(graphics::par(op), add = TRUE)
    plot(hc, labels = labels, main = paste0(
        module, " — sample dendrogram\n(correlation distance on relative methylation)"
    ), xlab = "", sub = "", cex = 0.7, hang = -1)
    graphics::mtext(
        "Leaf colors = Treatment (PBS / WF / HDM / WFHDM)",
        side = 1, line = 4.5, cex = 0.7
    )
    # Color leaves via colored bars under dendrogram
    ordered_cols <- leaf_cols[hc$order]
    n <- length(ordered_cols)
    usr <- graphics::par("usr")
    y0 <- usr[3]
    y1 <- y0 + 0.04 * (usr[4] - usr[3])
    for (i in seq_len(n)) {
        graphics::rect(
            i - 0.5, y0, i + 0.5, y1,
            col = ordered_cols[[i]], border = NA, xpd = NA
        )
    }
    invisible(hc)
}

plot_all_module_panels <- function(regions, meth, MEs, treatment, tx_levels,
                                   tx_colors, modules = NULL,
                                   overwrite = FALSE) {
    if (is.null(modules)) {
        modules <- setdiff(unique(as.character(regions$module)), "grey")
    }
    modules <- setdiff(modules, "grey")
    # Stable order: ME column order when available
    me_cols <- setdiff(colnames(MEs), c("grey", "MEgrey"))
    modules <- c(intersect(me_cols, modules), setdiff(modules, me_cols))

    if (is.null(names(treatment))) {
        if (length(treatment) != nrow(MEs)) {
            stop("treatment must be named by sample or length-match MEs rows")
        }
        names(treatment) <- rownames(MEs)
    }

    for (mod in modules) {
        panel <- paste0(mod, "_Module_Meth_ME_Panel.png")
        dendro <- paste0(mod, "_Sample_Dendrogram_by_Meth.png")
        if (overwrite || !file.exists(panel)) {
            tryCatch(
                plot_module_meth_ME_panel(
                    mod, regions, meth, MEs, treatment,
                    tx_levels, tx_colors, file = panel
                ),
                error = function(e) {
                    message("[plot] panel failed for ", mod, ": ",
                            conditionMessage(e))
                }
            )
        } else {
            message("[resume] Keeping ", panel)
        }
        if (overwrite || !file.exists(dendro)) {
            tryCatch(
                plot_module_sample_dendro(
                    mod, regions, meth, treatment,
                    tx_levels, tx_colors, file = dendro
                ),
                error = function(e) {
                    message("[plot] dendro failed for ", mod, ": ",
                            conditionMessage(e))
                }
            )
        } else {
            message("[resume] Keeping ", dendro)
        }
    }
    invisible(modules)
}
