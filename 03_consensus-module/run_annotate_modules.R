#!/usr/bin/env Rscript
# Annotate consensus modules and run local mouse enrichment.
#
# Module labels are the shared consensus colors in
# shared/Consensus_Region_Assignments.tsv. Gene links and enrichment use
# local rGREAT::great() against mm10. The Stanford GREAT web API used by
# comethyl::annotateModule() / enrichModule() is not used.
#
# Modules:
#   COMETHYL_ENRICH_MODULES=hits   best exposure-hit colors (default)
#   COMETHYL_ENRICH_MODULES=sig    modules with nominal bicor p < 0.05
#   COMETHYL_ENRICH_MODULES=all    every non-grey consensus module
#   COMETHYL_ENRICH_MODULES=red|green|pink3
#
# Ontologies: GO MF/BP/CC and Mouse Phenotype (Enrichr MGI MP level 4).

lib <- Sys.getenv("COMETHYL_LIB", unset = "")
if (!nzchar(lib)) {
    stop("COMETHYL_LIB is empty. Launch this script from run_annotate_modules.sh.")
}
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
if (!identical(genome, "mm10")) {
    stop("This annotation script is built for mm10 (got ", genome, ").")
}
results_root <- Sys.getenv(
    "COMETHYL_OUT",
    unset = "/home/yfzlin/prenatal_exposure_model-comethyl/work/03_consensus-module/results"
)
assign_path <- file.path(results_root, "shared", "Consensus_Region_Assignments.tsv")
hits_path <- file.path(results_root, "shared", "Best_Treatment_Hits_bySex.txt")
out_dir <- file.path(results_root, "shared", "enrichment")
if (!file.exists(assign_path)) stop("Missing ", assign_path)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
setwd(out_dir)
message("[annotate] Assignments: ", assign_path)
message("[annotate] Output: ", out_dir)

regions <- utils::read.delim(assign_path, check.names = FALSE, stringsAsFactors = FALSE)
need <- c("RegionID", "chr", "start", "end", "module")
missing <- setdiff(need, colnames(regions))
if (length(missing)) {
    stop("Consensus_Region_Assignments.tsv is missing: ",
         paste(missing, collapse = ", "))
}
regions$module <- as.character(regions$module)
assigned <- sort(setdiff(unique(regions$module), "grey"))
if (!length(assigned)) stop("No non-grey consensus modules in ", assign_path)

module_spec <- trimws(Sys.getenv("COMETHYL_ENRICH_MODULES", unset = "hits"))
# sbatch --export splits on commas, so lists may use | or ; as well.
if (!nzchar(module_spec) || identical(module_spec, "hits")) {
    if (!file.exists(hits_path)) {
        stop("COMETHYL_ENRICH_MODULES=hits but missing ", hits_path)
    }
    hits <- utils::read.delim(hits_path, check.names = FALSE, stringsAsFactors = FALSE)
    interest <- unique(as.character(hits$module))
    interest <- setdiff(interest, c("grey", NA))
    message("[annotate] Exposure-hit modules: ", paste(interest, collapse = ", "))
} else if (identical(module_spec, "sig")) {
    sig_path <- file.path(results_root, "shared", "Significant_ME_Trait_Pairs.txt")
    if (!file.exists(sig_path)) {
        stop("COMETHYL_ENRICH_MODULES=sig but missing ", sig_path)
    }
    sig <- utils::read.delim(sig_path, check.names = FALSE, stringsAsFactors = FALSE)
    if (!nrow(sig)) {
        message("[annotate] No modules with nominal p < 0.05; enrichment skipped")
        writeLines(
            "No module-trait pairs with nominal p < 0.05. Nothing annotated.",
            con = file.path(out_dir, "ENRICHMENT_NOTES.txt")
        )
        quit(save = "no", status = 0)
    }
    interest <- unique(as.character(sig$module))
    interest <- setdiff(interest, c("grey", NA))
    message("[annotate] Significant modules: ", paste(interest, collapse = ", "))
} else if (identical(module_spec, "all")) {
    interest <- assigned
    message("[annotate] All non-grey modules: ", length(interest))
} else {
    interest <- trimws(strsplit(module_spec, "[,|;]", perl = TRUE)[[1]])
    interest <- interest[nzchar(interest)]
}
missing_mods <- setdiff(interest, assigned)
if (length(missing_mods)) {
    stop("Modules not in the consensus assignments: ",
         paste(missing_mods, collapse = ", "))
}
if (!length(interest)) stop("No modules selected for annotation.")
message("[annotate] Modules to annotate: ", paste(interest, collapse = ", "))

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
message("[annotate] Background regions (including grey): ", length(bg_gr))

message("[annotate] Loading GO gene sets from org.Mm.eg.db")
go_sets <- list(
    "GO Biological Process" = getGeneSetsFromOrgDb(org.Mm.eg.db, ontology = "BP"),
    "GO Molecular Function" = getGeneSetsFromOrgDb(org.Mm.eg.db, ontology = "MF"),
    "GO Cellular Component" = getGeneSetsFromOrgDb(org.Mm.eg.db, ontology = "CC")
)
for (nm in names(go_sets)) {
    message("  ", nm, ": ", length(go_sets[[nm]]), " sets")
}

cache_dir <- Sys.getenv("COMETHYL_CACHE", unset = tempdir())
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
mpo_txt <- file.path(cache_dir, "MGI_Mammalian_Phenotype_Level_4_2019.txt")
if (!file.exists(mpo_txt) || file.info(mpo_txt)$size < 1000) {
    url <- paste0(
        "https://maayanlab.cloud/Enrichr/geneSetLibrary?",
        "mode=text&libraryName=MGI_Mammalian_Phenotype_Level_4_2019"
    )
    message("[annotate] Fetching Mouse Phenotype: ", url)
    ok <- tryCatch({
        utils::download.file(url, destfile = mpo_txt, quiet = TRUE, mode = "wb")
        file.exists(mpo_txt) && file.info(mpo_txt)$size > 1000
    }, error = function(e) {
        message("[annotate] download failed: ", conditionMessage(e))
        FALSE
    })
    if (!isTRUE(ok)) message("[annotate] Mouse Phenotype unavailable; GO only")
}

load_enrichr_mp_entrez <- function(path) {
    lines <- readLines(path, warn = FALSE)
    lines <- lines[nzchar(lines)]
    if (!length(lines)) return(list())
    message("[annotate] Mapping phenotype symbols -> Entrez")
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
        genes_up <- unique(toupper(parts[-(1:2)]))
        genes_up <- genes_up[nzchar(genes_up)]
        entrez <- unique(unlist(entrez_by_up[genes_up], use.names = FALSE))
        entrez <- entrez[!is.na(entrez) & nzchar(entrez)]
        if (length(entrez) < 5L) next
        n_keep <- n_keep + 1L
        names_vec[[n_keep]] <- parts[[1]]
        sets[[n_keep]] <- entrez
    }
    if (!n_keep) return(list())
    stats::setNames(sets[seq_len(n_keep)], names_vec[seq_len(n_keep)])
}

if (file.exists(mpo_txt) && file.info(mpo_txt)$size > 1000) {
    mp_sets <- tryCatch(load_enrichr_mp_entrez(mpo_txt), error = function(e) {
        message("[annotate] MPO load failed: ", conditionMessage(e))
        list()
    })
    if (length(mp_sets)) {
        go_sets[["Mouse Phenotype"]] <- mp_sets
        message("  Mouse Phenotype: ", length(mp_sets), " sets")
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
        message("[annotate] Keeping ", basename(png_file))
        return(invisible(png_file))
    }
    if (is.null(enrichment) || !nrow(enrichment)) {
        message("[annotate] No terms to plot for ", file)
        return(invisible(NULL))
    }
    if (!"log_p" %in% names(enrichment)) {
        enrichment$log_p <- -log10(pmax(enrichment$p, .Machine$double.xmin))
    }
    plotEnrichment(enrichment, nTerms = nTerms, file = file)
    ensure_png(file)
}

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

anno_rows <- list()
for (mod in interest) {
    message("[annotate] ===== Module: ", mod, " =====")
    fg_df <- regions[regions$module == mod, , drop = FALSE]
    fg_gr <- regions_to_gr(fg_df)
    message("[annotate] Foreground regions: ", length(fg_gr))

    assoc_file <- paste0(mod, "_Region_Gene_Associations.txt")
    gene_file <- paste0(mod, "_Gene_List.txt")
    if (!file.exists(assoc_file) || !file.exists(gene_file)) {
        message("[annotate] Region-gene associations (", mod, ")")
        res0 <- great(
            fg_gr,
            gene_sets = go_sets[["GO Biological Process"]],
            tss_source = tss_source,
            background = bg_gr,
            mode = "basalPlusExt",
            cores = 1,
            verbose = TRUE
        )
        assoc_df <- as.data.frame(getRegionGeneAssociations(res0))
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
        message("[annotate] Wrote ", gene_file, " (", length(gene_symbols), " genes)")
    } else {
        message("[annotate] Resume: ", assoc_file)
        genes <- utils::read.delim(gene_file, stringsAsFactors = FALSE)
        gene_symbols <- if ("gene_symbol" %in% names(genes)) {
            as.character(genes$gene_symbol)
        } else {
            character(0)
        }
    }
    anno_rows[[mod]] <- data.frame(
        module = mod,
        n_regions = nrow(fg_df),
        n_genes = length(gene_symbols),
        stringsAsFactors = FALSE
    )

    enrich_file <- paste0(mod, "_Module_Enrichment.txt")
    nominal_file <- paste0(mod, "_Module_Enrichment_nominal.txt")
    if (file.exists(enrich_file) && file.exists(nominal_file)) {
        message("[annotate] Resume: ", enrich_file)
        enrich <- utils::read.delim(enrich_file, check.names = FALSE)
    } else {
        enrich_parts <- list()
        nominal_parts <- list()
        for (onto in names(go_sets)) {
            message("[annotate] ", mod, " / ", onto)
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
                message("[annotate] great() failed for ", onto, ": ",
                        conditionMessage(e))
                NULL
            })
            if (is.null(res)) next
            tab <- getEnrichmentTable(res)
            if (!nrow(tab)) next
            tab$ontology <- onto
            tab$ID <- as.character(tab$id)
            desc <- if ("description" %in% names(tab)) {
                as.character(tab$description)
            } else {
                rep(NA_character_, nrow(tab))
            }
            tab$term <- ifelse(is.na(desc) | !nzchar(desc), tab$ID, desc)
            tab$p <- tab$p_value
            tab$p_adj <- if ("p_adjust" %in% names(tab)) {
                tab$p_adjust
            } else {
                p.adjust(tab$p_value, method = "fdr")
            }
            tab$log_p <- -log10(pmax(tab$p, .Machine$double.xmin))
            tab$region_hits <- tab$observed_region_hits
            out_cols <- intersect(
                c("ID", "term", "ontology", "fold_enrichment",
                  "region_hits", "genome_fraction", "p", "p_adj", "log_p"),
                names(tab)
            )
            nom <- tab[!is.na(tab$p) & tab$p <= 0.01 &
                           tab$region_hits >= 2, out_cols, drop = FALSE]
            if (nrow(nom)) nominal_parts[[onto]] <- nom
            keep <- !is.na(tab$p_adj) & tab$p_adj <= 0.01 & tab$region_hits >= 2
            tab <- tab[keep, out_cols, drop = FALSE]
            if (nrow(tab)) enrich_parts[[onto]] <- tab
        }
        empty <- data.frame(
            ID = character(), term = character(), ontology = character(),
            fold_enrichment = numeric(), region_hits = integer(),
            p = numeric(), p_adj = numeric(), log_p = numeric(),
            stringsAsFactors = FALSE
        )
        enrich <- if (length(enrich_parts)) {
            do.call(rbind, enrich_parts)
        } else {
            empty
        }
        nominal <- if (length(nominal_parts)) {
            do.call(rbind, nominal_parts)
        } else {
            empty
        }
        if (nrow(enrich)) enrich <- enrich[order(enrich$p_adj, enrich$p), , drop = FALSE]
        if (nrow(nominal)) nominal <- nominal[order(nominal$p, nominal$p_adj), , drop = FALSE]
        utils::write.table(enrich, file = enrich_file, sep = "\t",
                           quote = FALSE, row.names = FALSE)
        utils::write.table(nominal, file = nominal_file, sep = "\t",
                           quote = FALSE, row.names = FALSE)
        message("[annotate] ", enrich_file, ": ", nrow(enrich),
                " FDR terms; ", nominal_file, ": ", nrow(nominal), " nominal")
    }
    if (!is.null(enrich) && nrow(enrich)) {
        plot_enrich_local(enrich, paste0(mod, "_Module_Enrichment_Plot.pdf"))
    }
    if (file.exists(nominal_file)) {
        nom <- utils::read.delim(nominal_file, check.names = FALSE)
        if (nrow(nom)) {
            plot_enrich_local(nom, paste0(mod, "_Module_Enrichment_nominal_Plot.pdf"))
        }
    }
}

summary_df <- do.call(rbind, anno_rows)
utils::write.table(summary_df, file = "Annotated_Module_Summary.txt",
                   sep = "\t", quote = FALSE, row.names = FALSE)

writeLines(c(
    paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("genome:", genome),
    "method: local rGREAT::great (mm10 TxDb TSS; org.Mm.eg.db GO)",
    paste("tss_source:", tss_source),
    "mode: basalPlusExt",
    paste("modules:", paste(interest, collapse = ", ")),
    paste("n_modules:", length(interest)),
    paste("ontologies:", paste(names(go_sets), collapse = "; ")),
    "Mouse Phenotype source: Enrichr MGI_Mammalian_Phenotype_Level_4_2019",
    "FDR table: p_adj<=0.01 and region_hits>=2",
    "nominal table: p<=0.01 and region_hits>=2",
    "background: all consensus regions, including grey",
    paste("assignments:", assign_path)
), con = "ENRICHMENT_NOTES.txt")

message("[annotate] Done. See ", out_dir)
