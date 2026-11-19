#!/usr/bin/env Rscript
# Load prenatal-exposure sample metadata and EMSeq annotation tables,
# then build a combined sample table.

suppressPackageStartupMessages({
    library(openxlsx)
})

options(stringsAsFactors = FALSE)

sample_info_path <- "/quobyte/hgjigrp/Yifan/sample_info.xlsx"
annotation_path <- "/quobyte/hgjigrp/Yifan/EMSeq_annotation_no_outliers.txt"

for (path in c(sample_info_path, annotation_path)) {
    if (!file.exists(path)) {
        stop("Input file not found: ", path)
    }
}

# ---- Sample info (xlsx) -----------------------------------------------------
sample_info <- openxlsx::read.xlsx(sample_info_path, check.names = FALSE)
message("[prelim] Loaded sample_info: ", nrow(sample_info), " rows, ",
        ncol(sample_info), " columns")

# ---- EMSeq annotation (tsv) -------------------------------------------------
annotation <- utils::read.delim(annotation_path, check.names = FALSE)
message("[prelim] Loaded EMSeq annotation: ", nrow(annotation), " rows, ",
        ncol(annotation), " columns")

# ---- Combined table ---------------------------------------------------------
# Treatment group from sample_info (PBS / WF / HDM / WFHDM).
# Annot_treatment keeps the annotation postfix form (PBS1, HDM+WF6, ...).
# Label is Sample_id_Annot_treatment (e.g. HJD200_PBS1) for plot axes.
if (!identical(sample_info$Name, annotation$Sample_ID)) {
    stop("sample_info$Name and annotation$Sample_ID do not match in order.")
}

replicate_id <- as.integer(sub(".*?([0-9]+)$", "\\1", annotation$Treatment))
if (anyNA(replicate_id)) {
    stop("Could not parse replicate id from: ",
         paste(annotation$Treatment[is.na(replicate_id)], collapse = ", "))
}

label <- paste(annotation$Sample_ID, annotation$Treatment, sep = "_")

combined <- data.frame(
    Sample_id = annotation$Sample_ID,
    Label = label,
    Tissue_type = annotation$Tissue_type,
    Treatment = sample_info$Treatment,
    Annot_treatment = annotation$Treatment,
    Replicate_id = replicate_id,
    `Age_(days)` = annotation[["Age_(days)"]],
    Sex = annotation$Sex,
    check.names = FALSE,
    stringsAsFactors = FALSE
)

out_path <- file.path(
    "/home/yfzlin/prenatal_exposure_model-comethyl/02_prelim",
    "sample_info.csv"
)
utils::write.csv(combined, out_path, row.names = FALSE)
message("[prelim] Wrote ", nrow(combined), " rows to ", out_path)
print(combined)
