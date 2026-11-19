# Integer-aligned n bins for region / SD QC plots.
#
# comethyl::plotRegionStats / plotSDstats use geom_histogram / geom_bin2d with
# bins=30 on integer n, which creates empty bins between integers. These
# helpers redraw the filtered panels with n bins [k, k+1).
#
# Sourced by run_cpg_cluster.R. Can also be run standalone:
#   Rscript 02_prelim/plot_region_stats_integer_n.R

suppressPackageStartupMessages({
    library(ggplot2)
    library(scales)
    library(reshape2)
})

.integer_n_histCol <- "#132B43"
.integer_n_lineCol <- "red"
.integer_n_maxQuantile <- 0.99

plot_region_stats_integer_n <- function(regions,
                                        file = "Filtered_Region_Plots_integer_n.pdf",
                                        maxQuantile = .integer_n_maxQuantile,
                                        title_prefix = "Filtered") {
    if (!requireNamespace("patchwork", quietly = TRUE)) {
        warning("[integer-n] patchwork not installed; skipping ", file)
        return(invisible(NULL))
    }

    variables <- c("width", "n", "covMin", "covMean", "methMean", "methSD")
    medians <- data.frame(
        variable = factor(variables, levels = variables),
        value = sapply(regions[, variables], median)
    )

    reg <- regions
    if (maxQuantile < 1) {
        for (v in c("width", "n", "covMin", "covMean")) {
            q <- as.numeric(quantile(reg[[v]], probs = maxQuantile))
            reg[[v]][reg[[v]] >= q] <- NA
        }
    }

    n_ok <- reg$n[!is.na(reg$n)]
    n_tab <- as.data.frame(table(n = n_ok))
    n_tab$n <- as.integer(as.character(n_tab$n))
    n_tab <- n_tab[order(n_tab$n), ]
    names(n_tab)[2] <- "Freq"

    long <- reshape2::melt(
        reg[, c("RegionID", variables)],
        id.vars = "RegionID"
    )

    make_cont <- function(var) {
        d <- long[long$variable == var & !is.na(long$value), ]
        ggplot(d, aes(x = value)) +
            geom_histogram(bins = 30, fill = .integer_n_histCol,
                           color = .integer_n_histCol, na.rm = TRUE) +
            geom_vline(xintercept = medians$value[medians$variable == var],
                       color = .integer_n_lineCol, linewidth = 0.55) +
            scale_x_continuous(breaks = breaks_pretty(n = 4)) +
            scale_y_continuous(expand = expansion(mult = c(0.008, 0.05))) +
            labs(x = var, y = NULL) +
            theme_bw(base_size = 14) +
            theme(
                axis.text.y = element_blank(),
                axis.ticks.y = element_blank(),
                panel.grid = element_blank(),
                plot.margin = margin(6, 8, 4, 6)
            )
    }

    p_n_panel <- ggplot(n_tab, aes(x = n, y = Freq)) +
        geom_col(width = 1, fill = .integer_n_histCol, color = .integer_n_histCol) +
        geom_vline(xintercept = medians$value[medians$variable == "n"],
                   color = .integer_n_lineCol, linewidth = 0.55) +
        scale_x_continuous(breaks = breaks_pretty(n = 6)) +
        scale_y_continuous(expand = expansion(mult = c(0.008, 0.05))) +
        labs(x = "n", y = NULL) +
        theme_bw(base_size = 14) +
        theme(
            axis.text.y = element_blank(),
            axis.ticks.y = element_blank(),
            panel.grid = element_blank(),
            plot.margin = margin(6, 8, 4, 6)
        )

    panel <- (make_cont("width") | p_n_panel | make_cont("covMin")) /
        (make_cont("covMean") | make_cont("methMean") | make_cont("methSD")) +
        patchwork::plot_annotation(
            title = paste0(title_prefix, " region stats (n: integer bins [k,k+1))"),
            subtitle = sprintf(
                paste0("n bars = exact count at each integer; red = median; ",
                       "x capped at %.0fth pct for width/n/covMin/covMean"),
                maxQuantile * 100
            ),
            theme = theme(
                plot.title = element_text(size = 16, face = "bold"),
                plot.subtitle = element_text(size = 10)
            )
        )

    stem <- sub("\\.pdf$", "", file, ignore.case = TRUE)
    ggsave(paste0(stem, ".pdf"), panel, width = 11, height = 8.5)
    ggsave(paste0(stem, ".png"), panel, width = 11, height = 8.5, dpi = 150)
    message("[integer-n] Wrote ", basename(stem), ".{pdf,png}")
    invisible(panel)
}

plot_sd_stats_integer_n <- function(regions,
                                    file = "Filtered_SD_Plots_integer_n.pdf",
                                    maxQuantile = .integer_n_maxQuantile,
                                    title_prefix = "Filtered") {
    if (!requireNamespace("patchwork", quietly = TRUE)) {
        warning("[integer-n] patchwork not installed; skipping ", file)
        return(invisible(NULL))
    }

    reg <- regions
    if (maxQuantile < 1) {
        reg$n[reg$n >= quantile(reg$n, probs = maxQuantile)] <- NA
        reg$covMin[reg$covMin >= quantile(reg$covMin, probs = maxQuantile)] <- NA
        reg$covMean[reg$covMean >= quantile(reg$covMean, probs = maxQuantile)] <- NA
    }

    n_ok <- reg[!is.na(reg$n), c("n", "methSD")]
    x_breaks <- seq(min(n_ok$n), max(n_ok$n) + 1L)
    y_breaks <- seq(min(n_ok$methSD), max(n_ok$methSD), length.out = 31)

    theme_sd <- theme_bw(base_size = 14) +
        theme(panel.grid = element_blank(), legend.background = element_blank())

    make_cont <- function(xvar, show_legend = FALSE) {
        d <- reg[!is.na(reg[[xvar]]), ]
        ggplot(d, aes(x = .data[[xvar]], y = methSD)) +
            geom_bin2d(bins = 30, na.rm = TRUE) +
            scale_fill_continuous(name = "Count", trans = "log10") +
            scale_x_continuous(breaks = breaks_pretty(n = 4),
                               expand = expansion(mult = c(0.0062, 0.05))) +
            scale_y_continuous(breaks = breaks_pretty(n = 4),
                               expand = expansion(mult = c(0.006, 0.05))) +
            labs(x = xvar, y = "methSD") +
            theme_sd +
            theme(
                legend.position = if (show_legend) "right" else "none",
                plot.margin = margin(6, 8, 4, 6)
            )
    }

    p_n_panel <- ggplot(n_ok, aes(x = n, y = methSD)) +
        geom_bin2d(breaks = list(x = x_breaks, y = y_breaks), na.rm = TRUE) +
        scale_fill_continuous(name = "Count", trans = "log10") +
        scale_x_continuous(breaks = breaks_pretty(n = 6),
                           expand = expansion(mult = c(0.0062, 0.05))) +
        scale_y_continuous(breaks = breaks_pretty(n = 4),
                           expand = expansion(mult = c(0.006, 0.05))) +
        labs(x = "n", y = "methSD") +
        theme_sd +
        theme(legend.position = "none", plot.margin = margin(6, 8, 4, 6))

    panel <- (p_n_panel | make_cont("covMin")) /
        (make_cont("covMean") | make_cont("methMean", show_legend = TRUE)) +
        patchwork::plot_layout(guides = "collect") +
        patchwork::plot_annotation(
            title = paste0(title_prefix, " SD plots (n: integer bins [k,k+1))"),
            subtitle = sprintf(
                paste0("n x-bins aligned to integers; other panels use bins=30. ",
                       "x capped at %.0fth pct for n/covMin/covMean."),
                maxQuantile * 100
            ),
            theme = theme(
                plot.title = element_text(size = 16, face = "bold"),
                plot.subtitle = element_text(size = 10)
            )
        ) & theme(legend.position = "right")

    stem <- sub("\\.pdf$", "", file, ignore.case = TRUE)
    ggsave(paste0(stem, ".pdf"), panel, width = 10, height = 8.5)
    ggsave(paste0(stem, ".png"), panel, width = 10, height = 8.5, dpi = 150)
    message("[integer-n] Wrote ", basename(stem), ".{pdf,png}")
    invisible(panel)
}

# Standalone entry point (when executed with Rscript, not sourced).
if (sys.nframe() == 0L) {
    out_dir <- Sys.getenv(
        "COMETHYL_OUT",
        unset = "/home/yfzlin/prenatal_exposure_model-comethyl/work/02_prelim/results"
    )
    fr_path <- file.path(out_dir, "Filtered_Regions.txt")
    if (!file.exists(fr_path)) stop("Missing ", fr_path)
    setwd(out_dir)
    fr <- utils::read.delim(fr_path, check.names = FALSE)
    plot_region_stats_integer_n(fr)
    plot_sd_stats_integer_n(fr)
}
