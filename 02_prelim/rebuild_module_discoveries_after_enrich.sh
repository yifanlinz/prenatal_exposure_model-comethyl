#!/usr/bin/env bash
# After enrichment finishes: ensure nominal/FDR PNGs exist, drop duplicate PDFs,
# rebuild Module_Discoveries.pdf for the covMin15 run.
#
#SBATCH --job-name=comethyl-discPDF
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

echo "run: $RUN"

# Convert any enrichment PDFs that lack PNGs; then drop PDFs with matching PNG
export R_LIBS_USER="$COMETHYL_LIB"
export COMETHYL_LIB
export COMETHYL_OUT
export COMETHYL_PLOT_RUN="$RUN_NAME"

set +e
source /etc/profile.d/modules.sh
set -e
module load R/4.4.2

# Plot nominal for any module that has nominal table but no nominal plot
Rscript --vanilla "$SCRIPT_DIR/plot_nominal_enrichment.R" || true

# Ensure FDR enrichment PNGs
shopt -s nullglob
for pdf in *_Module_Enrichment_Plot.pdf; do
  png="${pdf%.pdf}.png"
  if [[ ! -f "$png" ]]; then
    pdftoppm -png -r 150 "$pdf" "${pdf%.pdf}"
    # collapse single-page -1 suffix if present
    if [[ -f "${pdf%.pdf}-1.png" && ! -f "$png" ]]; then
      mv -f "${pdf%.pdf}-1.png" "$png"
    fi
  fi
done
shopt -u nullglob

# Cleanup: delete PDFs that have matching PNG (user preference)
n=0
while IFS= read -r -d '' pdf; do
  png="${pdf%.pdf}.png"
  if [[ -f "$png" ]]; then
    rm -f "$pdf"
    n=$((n + 1))
  fi
done < <(find "$RUN" -maxdepth 1 -type f -name '*.pdf' -print0)
echo "removed $n PDFs with matching PNG"

python3 "$SCRIPT_DIR/make_module_discoveries_pdf.py" "$RUN"
ls -lh "$RUN/Module_Discoveries.pdf"
pdfinfo "$RUN/Module_Discoveries.pdf" 2>/dev/null | grep Pages || true
echo "Done."
