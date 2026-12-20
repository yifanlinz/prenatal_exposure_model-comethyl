#!/usr/bin/env bash
# After enrichment job: move GSEA outputs into gsea/Mxx_color/ and rebuild
# Module_Discoveries.pdf. Does not re-plot modules or delete panels.
#
#SBATCH --job-name=comethyl-gseaPDF
#SBATCH --account=publicgrp
#SBATCH --partition=low
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=1:00:00
#SBATCH --output=/home/yfzlin/prenatal_exposure_model-comethyl/work/02_prelim/logs/%x-%j.out
#SBATCH --error=/home/yfzlin/prenatal_exposure_model-comethyl/work/02_prelim/logs/%x-%j.err

set -euo pipefail
SCRIPT_DIR="/home/yfzlin/prenatal_exposure_model-comethyl/02_prelim"
# shellcheck disable=SC1091
source "$SCRIPT_DIR/config.sh"

RUN_NAME="${COMETHYL_PLOT_RUN:-run_covMin15_methSD075_minSize100_deepSplit2}"
RUN="$COMETHYL_OUT/$RUN_NAME"
cd "$RUN"
echo "collect gsea: $RUN"

if [[ ! -f Module_Discoveries_ID_map.txt ]]; then
    echo "Missing Module_Discoveries_ID_map.txt" >&2
    exit 1
fi

# Nominal plots for any module that has tables but no plot
export R_LIBS_USER="$COMETHYL_LIB"
export COMETHYL_LIB
export COMETHYL_OUT
export COMETHYL_PLOT_RUN="$RUN_NAME"
set +e
source /etc/profile.d/modules.sh
set -e
module load R/4.4.2
# plot_nominal looks in run root; temporarily no-op if files already in gsea
Rscript --vanilla "$SCRIPT_DIR/plot_nominal_enrichment.R" || true

while IFS=$'\t' read -r mid color folder n_regions traits min_p; do
    [[ "$mid" == "module_id" ]] && continue
    dest="gsea/$folder"
    mkdir -p "$dest"
    for stem in \
        "${color}_Module_Enrichment" \
        "${color}_Module_Enrichment_nominal" \
        "${color}_Module_Enrichment_Plot" \
        "${color}_Module_Enrichment_nominal_Plot" \
        "${color}_Gene_List" \
        "${color}_Region_Gene_Associations"
    do
        for ext in txt png pdf; do
            if [[ -f "${stem}.${ext}" ]]; then
                mv -f "${stem}.${ext}" "$dest/"
            fi
        done
    done
done < Module_Discoveries_ID_map.txt

# PDF → PNG inside gsea, drop PDFs
if command -v pdftoppm >/dev/null; then
    find gsea -name '*.pdf' -print0 | while IFS= read -r -d '' pdf; do
        png="${pdf%.pdf}.png"
        [[ -f "$png" ]] && { rm -f "$pdf"; continue; }
        stem="${pdf%.pdf}"
        pdftoppm -png -r 150 "$pdf" "$stem" || true
        [[ -f "${stem}-1.png" ]] && mv -f "${stem}-1.png" "$png"
        [[ -f "$png" ]] && rm -f "$pdf"
    done
fi

# Ensure nominal plots exist inside each gsea folder (plot from tables)
export R_LIBS_USER="$COMETHYL_LIB"
Rscript --vanilla - <<'RS'
suppressPackageStartupMessages(library(comethyl))
ensure_png <- function(pdf_file, dpi = 150) {
  if (!file.exists(pdf_file)) return(invisible(NULL))
  pdftoppm <- Sys.which("pdftoppm")
  if (!nzchar(pdftoppm)) return(invisible(NULL))
  stem <- sub("\\.pdf$", "", pdf_file)
  system2(pdftoppm, c("-png", "-r", as.character(dpi), pdf_file, stem))
  pages <- list.files(dirname(pdf_file),
                      pattern = paste0("^", basename(stem), "-[0-9]+\\.png$"),
                      full.names = TRUE)
  if (length(pages) == 1L) file.rename(pages, paste0(stem, ".png"))
  png <- paste0(stem, ".png")
  if (file.exists(png)) unlink(pdf_file)
}
dirs <- list.dirs("gsea", recursive = FALSE)
for (d in dirs) {
  noms <- list.files(d, pattern = "_Module_Enrichment_nominal\\.txt$", full.names = TRUE)
  for (nf in noms) {
    color <- sub("_Module_Enrichment_nominal\\.txt$", "", basename(nf))
    out_png <- file.path(d, paste0(color, "_Module_Enrichment_nominal_Plot.png"))
    out_pdf <- file.path(d, paste0(color, "_Module_Enrichment_nominal_Plot.pdf"))
    if (file.exists(out_png)) next
    tab <- utils::read.delim(nf, check.names = FALSE)
    if (!nrow(tab)) next
    if (!"log_p" %in% names(tab)) {
      tab$log_p <- -log10(pmax(tab$p, .Machine$double.xmin))
    }
    message("[gsea] nominal plot ", color)
    plotEnrichment(tab, nTerms = 15, file = out_pdf)
    ensure_png(out_pdf)
  }
  # FDR plot if table non-empty and plot missing
  fdrs <- list.files(d, pattern = "_Module_Enrichment\\.txt$", full.names = TRUE)
  for (ff in fdrs) {
    if (grepl("nominal", basename(ff))) next
    color <- sub("_Module_Enrichment\\.txt$", "", basename(ff))
    out_png <- file.path(d, paste0(color, "_Module_Enrichment_Plot.png"))
    out_pdf <- file.path(d, paste0(color, "_Module_Enrichment_Plot.pdf"))
    if (file.exists(out_png)) next
    tab <- utils::read.delim(ff, check.names = FALSE)
    if (!nrow(tab)) next
    if (!"log_p" %in% names(tab)) {
      tab$log_p <- -log10(pmax(tab$p, .Machine$double.xmin))
    }
    message("[gsea] FDR plot ", color)
    plotEnrichment(tab, nTerms = 15, file = out_pdf)
    ensure_png(out_pdf)
  }
}
RS

python3 "$SCRIPT_DIR/make_module_discoveries_pdf.py" "$RUN"
ls -lh Module_Discoveries.pdf
find gsea -name '*_Module_Enrichment_nominal.txt' | wc -l | awk '{print "nominal tables:", $1}'
find gsea -name '*_Module_Enrichment_nominal_Plot.png' | wc -l | awk '{print "nominal plots:", $1}'
echo "Done."
