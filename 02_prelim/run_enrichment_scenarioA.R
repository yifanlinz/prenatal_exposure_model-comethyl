#!/usr/bin/env Rscript
# Mouse (mm10) annotation + local GREAT enrichment for a module-run folder.
#
# Stanford GREAT web service is currently unreliable with rGREAT 2.x /
# comethyl::enrichModule. This script uses local rGREAT::great() instead.
#
# Env overrides:
#   COMETHYL_ENRICH_RUN      subfolder under COMETHYL_OUT
#                            (default: run_minSize100_deepSplit1)
#   COMETHYL_ENRICH_MODULES  comma-separated module colors
#                            (default: turquoise,blue)
#
# Ontologies: GO MF/BP/CC (+ Mouse Phenotype via Enrichr MGI MP L4)
#
# Launch: sbatch run_enrichment_scenarioA.sh
# Bicor:  sbatch --export=ALL,COMETHYL_ENRICH_RUN=run_minSize100_deepSplit1_bicor \
#                run_enrichment_scenarioA.sh

lib <- Sys.getenv("COMETHYL_LIB", unset = "")
if (!nzchar(lib)) stop("COMETHYL_LIB is empty")
.libPaths(c(lib, .libPaths()))

suppressPackageStartupMessages({
    library(comethyl)
    library(rGREAT)
    library(GenomicRanges)
    library(org.Mm.eg.db)
    library(ggplot2)
    library(scales)
})

genome <- Sys.getenv("COMETHYL_GENOME", unset = "mm10")
results_root <- Sys.getenv(
    "COMETHYL_OUT",
    unset = "/home/yfzlin/prenatal_exposure_model-comethyl/work/02_prelim/results"
)
run_name <- Sys.getenv("COMETHYL_ENRICH_RUN", unset = "run_minSize100_deepSplit1")
a_dir <- file.path(results_root, run_name)
modules_path <- file.path(a_dir, "Modules.rds")
if (!file.exists(modules_path)) stop("Missing ", modules_path)

setwd(a_dir)
message("[enrich] Working in ", a_dir)
message("[enrich] Genome: ", genome, " (local rGREAT::great)")

modules <- readRDS("Modules.rds")
regions <- modules$regions
interest <- strsplit(
    Sys.getenv("COMETHYL_ENRICH_MODULES", unset = "turquoise,blue"),
    ",",
    fixed = TRUE
)[[1]]
interest <- trimws(interest)
interest <- interest[nzchar(interest)]
missing_mods <- setdiff(interest, unique(as.character(regions$module)))
if (length(missing_mods)) {
    stop("Modules not in ", run_name, ": ", paste(missing_mods, collapse = ", "))
}
message("[enrich] Modules: ", paste(interest, collapse = ", "))

tss_source <- "TxDb.Mmusculus.UCSC.mm10.knownGene"
if (!requireNamespace("TxDb.Mmusculus.UCSC.mm10.knownGene", quietly = TRUE)) {
    stop("Missing TxDb.Mmusculus.UCSC.mm10.knownGene")
}

regions_to_gr <- function(df) {
    gr <- GRanges(
        seqnames = df$chr,
        ranges = IRanges::IRanges(start = df$start, end = df$end),
        RegionID = df$RegionID
    )
    names(gr) <- df$RegionID
    gr
}

bg_gr <- regions_to_gr(regions)
message("[enrich] Background regions: ", length(bg_gr))

# ---- Gene sets --------------------------------------------------------------
message("[enrich] Loading GO gene sets from org.Mm.eg.db")
go_sets <- list(
    "GO Biological Process" = getGeneSetsFromOrgDb(org.Mm.eg.db, ontology = "BP"),
    "GO Molecular Function" = getGeneSetsFromOrgDb(org.Mm.eg.db, ontology = "MF"),
    "GO Cellular Component" = getGeneSetsFromOrgDb(org.Mm.eg.db, ontology = "CC")
)
for (nm in names(go_sets)) {
    message("  ", nm, ": ", length(go_sets[[nm]]), " sets")
}

# Mouse Phenotype: BaderLab Mouse_Phenotype GMTs are gone; use Enrichr MGI MP L4.
# rGREAT TxDb TSS uses Entrez IDs, so convert symbols -> Entrez via org.Mm.eg.db.
cache_dir <- Sys.getenv("COMETHYL_CACHE", unset = tempdir())
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
mpo_txt <- file.path(cache_dir, "MGI_Mammalian_Phenotype_Level_4_2019.txt")
fetch_mpo_enrichr <- function(dest) {
    url <- paste0(
        "https://maayanlab.cloud/Enrichr/geneSetLibrary?",
        "mode=text&libraryName=MGI_Mammalian_Phenotype_Level_4_2019"
    )
    message("[enrich] Fetching Mouse Phenotype (Enrichr MGI MP L4): ", url)
    tryCatch({
        utils::download.file(url, destfile = dest, quiet = TRUE, mode = "wb")
        file.exists(dest) && file.info(dest)$size > 1000
    }, error = function(e) {
        message("[enrich] download failed: ", conditionMessage(e))
        FALSE
    })
}
if (!file.exists(mpo_txt) || file.info(mpo_txt)$size < 1000) {
    if (!isTRUE(fetch_mpo_enrichr(mpo_txt))) {
        message("[enrich] Mouse Phenotype unavailable; GO only")
    }
}

load_enrichr_mp_entrez <- function(path) {
    lines <- readLines(path, warn = FALSE)
    lines <- lines[nzchar(lines)]
    if (!length(lines)) return(list())
    message("[enrich] Mapping phenotype symbols -> Entrez")
    sym_map <- AnnotationDbi::select(
        org.Mm.eg.db,
        keys = AnnotationDbi::keys(org.Mm.eg.db, keytype = "SYMBOL"),
        columns = "ENTREZID",
        keytype = "SYMBOL"
    )
    sym_map <- sym_map[!is.na(sym_map$ENTREZID) & !is.na(sym_map$SYMBOL), , drop = FALSE]
    entrez_by_up <- split(as.character(sym_map$ENTREZID), toupper(sym_map$SYMBOL))
    sets <- vector("list", length(lines))
    names_vec <- character(length(lines))
    n_keep <- 0L
    for (i in seq_along(lines)) {
        parts <- strsplit(lines[[i]], "\t", fixed = TRUE)[[1]]
        if (length(parts) < 3L) next
        term <- parts[[1]]
        genes_up <- unique(toupper(parts[-(1:2)]))
        genes_up <- genes_up[nzchar(genes_up)]
        entrez <- unique(unlist(entrez_by_up[genes_up], use.names = FALSE))
        entrez <- entrez[!is.na(entrez) & nzchar(entrez)]
        if (length(entrez) < 5L) next
        n_keep <- n_keep + 1L
        names_vec[[n_keep]] <- term
        sets[[n_keep]] <- entrez
    }
    if (!n_keep) return(list())
    stats::setNames(sets[seq_len(n_keep)], names_vec[seq_len(n_keep)])
}

if (file.exists(mpo_txt) && file.info(mpo_txt)$size > 1000) {
    message("[enrich] Loading Mouse Phenotype from ", mpo_txt)
    mp_sets <- tryCatch(load_enrichr_mp_entrez(mpo_txt), error = function(e) {
        message("[enrich] MPO load failed: ", conditionMessage(e))
        list()
    })
    if (length(mp_sets)) {
        go_sets[["Mouse Phenotype"]] <- mp_sets
        message("  Mouse Phenotype: ", length(mp_sets), " sets")
    } else {
        message("[enrich] Mouse Phenotype empty after Entrez mapping; GO only")
    }
}

ensure_png <- function(pdf_file, dpi = 150) {
    if (grepl("Run_Summary\\.pdf$", pdf_file)) return(invisible(NULL))
    if (!grepl("\\.pdf$", pdf_file, ignore.case = TRUE)) return(invisible(NULL))
    if (!file.exists(pdf_file)) return(invisible(NULL))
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

plot_enrich_local <- function(enrichment, file, nTerms = 15) {
    png_file <- sub("\\.pdf$", ".png", file, ignore.case = TRUE)
    if (file.exists(png_file)) {
        if (file.exists(file)) unlink(file)
        message("[enrich] Keeping ", basename(png_file))
        return(invisible(png_file))
    }
    if (is.null(enrichment) || !nrow(enrichment)) {
        message("[enrich] No significant terms to plot for ", file)
        return(invisible(NULL))
    }
    # Compatible with comethyl::plotEnrichment (term, log_p)
    if (!"log_p" %in% names(enrichment)) {
        enrichment$log_p <- -log10(pmax(enrichment$p, .Machine$double.xmin))
    }
    plotEnrichment(enrichment, nTerms = nTerms, file = file)
    ensure_png(file)
}

# ---- Per-module annotation + enrichment -------------------------------------
anno_rows <- list()

for (mod in interest) {
    message("[enrich] ===== Module: ", mod, " =====")
    fg_df <- regions[regions$module == mod, , drop = FALSE]
    fg_gr <- regions_to_gr(fg_df)
    message("[enrich] Foreground regions: ", length(fg_gr))

    # Associations / gene list from one local GREAT run (use BP sets)
    assoc_file <- paste0(mod, "_Region_Gene_Associations.txt")
    gene_file <- paste0(mod, "_Gene_List.txt")
    if (!file.exists(assoc_file) || !file.exists(gene_file)) {
        message("[enrich] Computing region-gene associations (", mod, ")")
        res0 <- great(
            fg_gr,
            gene_sets = go_sets[["GO Biological Process"]],
            tss_source = tss_source,
            background = bg_gr,
            mode = "basalPlusExt",
            cores = 1,
            verbose = TRUE
        )
        assoc <- getRegionGeneAssociations(res0)
        assoc_df <- as.data.frame(assoc)
        # Expand / flatten list-columns (CharacterList etc.) for write.table
        flatten_col <- function(x) {
            if (is.list(x) || inherits(x, "List")) {
                vapply(seq_along(x), function(i) {
                    xi <- x[[i]]
                    if (is.null(xi) || length(xi) == 0L) return("")
                    paste(as.character(xi), collapse = ";")
                }, character(1))
            } else {
                x
            }
        }
        list_cols <- names(assoc_df)[vapply(assoc_df, function(x) {
            is.list(x) || inherits(x, "List")
        }, logical(1))]
        for (cn in list_cols) assoc_df[[cn]] <- flatten_col(assoc_df[[cn]])

        genes_col_name <- intersect(
            c("annotated_genes", "gene", "genes"),
            names(assoc_df)
        )
        if (length(genes_col_name)) {
            gene_symbols <- sort(unique(unlist(strsplit(
                as.character(assoc_df[[genes_col_name[[1]]]]), ";", fixed = TRUE
            ))))
            gene_symbols <- gene_symbols[!is.na(gene_symbols) & nzchar(gene_symbols)]
        } else {
            gene_symbols <- character(0)
        }
        utils::write.table(assoc_df, file = assoc_file, sep = "\t",
                           quote = FALSE, row.names = FALSE)
        utils::write.table(
            data.frame(gene_symbol = gene_symbols, stringsAsFactors = FALSE),
            file = gene_file, sep = "\t", quote = FALSE, row.names = FALSE
        )
        message("[enrich] Wrote ", gene_file, " (", length(gene_symbols), " genes)")
        anno_rows[[mod]] <- data.frame(
            module = mod,
            n_regions = length(fg_gr),
            n_genes = length(gene_symbols),
            stringsAsFactors = FALSE
        )
    } else {
        message("[enrich] Resume: ", assoc_file, " / ", gene_file)
    }

    enrich_file <- paste0(mod, "_Module_Enrichment.txt")
    nominal_file <- paste0(mod, "_Module_Enrichment_nominal.txt")
    plot_file <- paste0(mod, "_Module_Enrichment_Plot.pdf")
    if (file.exists(enrich_file) && file.exists(nominal_file)) {
        message("[enrich] Resume: ", enrich_file, " / ", nominal_file)
        enrich <- utils::read.delim(enrich_file, check.names = FALSE)
    } else {
        enrich_parts <- list()
        nominal_parts <- list()
        for (onto in names(go_sets)) {
            message("[enrich] ", mod, " / ", onto)
            res <- tryCatch({
                great(
                    fg_gr,
                    gene_sets = go_sets[[onto]],
                    tss_source = tss_source,
                    background = bg_gr,
                    mode = "basalPlusExt",
                    cores = 1,
                    verbose = FALSE
                )
            }, error = function(e) {
                message("[enrich] great() failed for ", onto, ": ",
                        conditionMessage(e))
                NULL
            })
            if (is.null(res)) next
            tab <- getEnrichmentTable(res)
            if (!nrow(tab)) next
            # Standardize columns
            tab$ontology <- onto
            tab$ID <- as.character(tab$id)
            # Custom gene-set tables may omit description (label lives in id)
            desc <- if ("description" %in% names(tab)) {
                as.character(tab$description)
            } else {
                rep(NA_character_, nrow(tab))
            }
            tab$term <- ifelse(is.na(desc) | !nzchar(desc), tab$ID, desc)
            tab$p <- tab$p_value
            tab$p_adj <- if ("p_adjust" %in% names(tab)) tab$p_adjust else {
                p.adjust(tab$p_value, method = "fdr")
            }
            tab$log_p <- -log10(pmax(tab$p, .Machine$double.xmin))
            tab$region_hits <- tab$observed_region_hits
            out_cols <- intersect(
                c("ID", "term", "ontology", "fold_enrichment",
                  "region_hits", "genome_fraction", "p", "p_adj", "log_p"),
                names(tab)
            )
            # Nominal exploratory table: p<=0.01 & >=2 region hits
            nom <- tab[!is.na(tab$p) & tab$p <= 0.01 &
                           tab$region_hits >= 2, out_cols, drop = FALSE]
            message("  nominal p<=0.01: ", nrow(nom),
                    "; FDR<=0.01: ",
                    sum(!is.na(tab$p_adj) & tab$p_adj <= 0.01 &
                            tab$region_hits >= 2))
            if (nrow(nom)) nominal_parts[[onto]] <- nom
            keep <- !is.na(tab$p_adj) & tab$p_adj <= 0.01 &
                tab$region_hits >= 2
            tab <- tab[keep, out_cols, drop = FALSE]
            if (nrow(tab)) enrich_parts[[onto]] <- tab
        }
        empty <- data.frame(
            ID = character(), term = character(), ontology = character(),
            fold_enrichment = numeric(), region_hits = integer(),
            p = numeric(), p_adj = numeric(), log_p = numeric(),
            stringsAsFactors = FALSE
        )
        if (length(enrich_parts)) {
            enrich <- do.call(rbind, enrich_parts)
            enrich <- enrich[order(enrich$p_adj, enrich$p), , drop = FALSE]
        } else {
            enrich <- empty
        }
        if (length(nominal_parts)) {
            nominal <- do.call(rbind, nominal_parts)
            nominal <- nominal[order(nominal$p, nominal$p_adj), , drop = FALSE]
        } else {
            nominal <- empty
        }
        utils::write.table(enrich, file = enrich_file, sep = "\t",
                           quote = FALSE, row.names = FALSE)
        utils::write.table(nominal, file = nominal_file, sep = "\t",
                           quote = FALSE, row.names = FALSE)
        message("[enrich] Wrote ", enrich_file, " (", nrow(enrich),
                " FDR terms); ", nominal_file, " (", nrow(nominal),
                " nominal terms)")
    }
    # FDR plot when any FDR-significant terms exist
    if (!is.null(enrich) && nrow(enrich)) {
        plot_enrich_local(enrich, plot_file)
    }
    # Always plot nominal hits (p<=0.01) when present — independent of FDR
    if (file.exists(nominal_file)) {
        nom <- utils::read.delim(nominal_file, check.names = FALSE)
        if (nrow(nom)) {
            plot_enrich_local(
                nom, paste0(mod, "_Module_Enrichment_nominal_Plot.pdf")
            )
        }
    }
}

if (length(anno_rows)) {
    utils::write.table(
        do.call(rbind, anno_rows),
        file = "Annotated_turquoise_blue_Module_Summary.txt",
        sep = "\t", quote = FALSE, row.names = FALSE
    )
}

writeLines(c(
    paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("run:", run_name),
    paste("genome:", genome),
    "method: local rGREAT::great (Stanford GREAT web API unavailable)",
    paste("tss_source:", tss_source),
    "mode: basalPlusExt",
    paste("modules:", paste(interest, collapse = ", ")),
    paste("ontologies:", paste(names(go_sets), collapse = "; ")),
    "Mouse Phenotype source: Enrichr MGI_Mammalian_Phenotype_Level_4_2019 (symbols->Entrez)",
    "adjMethod: fdr; FDR table threshold: p_adj<=0.01; min_region_hits: 2",
    "nominal table: p<=0.01 & region_hits>=2 (exploratory; not FDR-significant)",
    "background: all filtered regions (incl. grey)",
    "note: filtered-region background is stringent; FDR hits may be zero even when nominal p is small"
), con = "ENRICHMENT_NOTES.txt")

message("[enrich] Done. See ", a_dir)
