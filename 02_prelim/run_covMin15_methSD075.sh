#!/usr/bin/env bash
# Intermediate region filter: covMin=15, methSD=0.075 (~288k regions).
# Module params match run_minSize100_deepSplit2 (deepSplit=2, minSize=100,
# mergeCutHeight=0.25, pearson adjacency).
#
# Creates:
#   .../results/run_covMin15_methSD075_minSize100_deepSplit2
#
#   bash 02_prelim/run_covMin15_methSD075.sh
#   DRY_RUN=1 bash 02_prelim/run_covMin15_methSD075.sh

set -euo pipefail

SCRIPT_DIR="/home/yfzlin/prenatal_exposure_model-comethyl/02_prelim"
# shellcheck disable=SC1091
source "$SCRIPT_DIR/config.sh"

RUN_NAME="run_covMin15_methSD075_minSize100_deepSplit2"
SRC_ROOT="$COMETHYL_OUT"
DEST="$COMETHYL_OUT/$RUN_NAME"
DRY_RUN="${DRY_RUN:-0}"

mkdir -p "$DEST" "${COMETHYL_SCRATCH}/02_prelim/logs"

echo "dest: $DEST"
echo "region filter: covMin=15, methSD=0.075 (~288k regions)"
echo "modules: deepSplit=2, minModuleSize=100, mergeCutHeight=0.25, corType=pearson"

link_upstream() {
    local f="$1"
    if [[ ! -e "$SRC_ROOT/$f" ]]; then
        echo "Missing upstream $SRC_ROOT/$f" >&2
        exit 1
    fi
    if [[ -e "$DEST/$f" || -L "$DEST/$f" ]]; then
        echo "  keep $f"
        return 0
    fi
    ln -s "$SRC_ROOT/$f" "$DEST/$f"
    echo "  linked $f"
}

echo "[1/3] Symlink shared CpG / unfiltered-region inputs"
link_upstream "Unfiltered_BSseq.rds"
link_upstream "Filtered_BSseq.rds"
link_upstream "Unfiltered_Regions.txt"
for f in CpG_Totals.txt CpG_Totals.png Region_Totals.txt Region_Totals.png \
         Unfiltered_Region_Plots.png Unfiltered_SD_Plots.png; do
    if [[ -e "$SRC_ROOT/$f" && ! -e "$DEST/$f" ]]; then
        ln -s "$SRC_ROOT/$f" "$DEST/$f"
        echo "  linked $f"
    fi
done

echo "[2/3] Clear any stale filtered/network artifacts in dest"
rm -f \
    "$DEST"/Filtered_Regions.txt \
    "$DEST"/Filtered_Region_Plots.pdf \
    "$DEST"/Filtered_Region_Plots.png \
    "$DEST"/Filtered_Region_Plots_integer_n.pdf \
    "$DEST"/Filtered_Region_Plots_integer_n.png \
    "$DEST"/Filtered_SD_Plots.pdf \
    "$DEST"/Filtered_SD_Plots.png \
    "$DEST"/Filtered_SD_Plots_integer_n.pdf \
    "$DEST"/Filtered_SD_Plots_integer_n.png \
    "$DEST"/Region_Methylation.rds \
    "$DEST"/Adjusted_Region_Methylation.rds \
    "$DEST"/Top_Principal_Components.rds \
    "$DEST"/Sample_Dendrogram.pdf \
    "$DEST"/Sample_Dendrogram.png \
    "$DEST"/Soft_Power.rds \
    "$DEST"/Soft_Power_Plots.pdf \
    "$DEST"/Soft_Power_Plots.png \
    "$DEST"/Modules.rds \
    "$DEST"/Modules.bed \
    "$DEST"/PARAMS.txt \
    "$DEST"/RUN_NOTES.txt

echo "[3/3] Submit job (low, 128G)"
if [[ "$DRY_RUN" == "1" ]]; then
    echo "DRY_RUN=1: not submitting"
    exit 0
fi

export COMETHYL_OUT="$DEST"
export COMETHYL_REGION_COVMIN=15
export COMETHYL_REGION_METHSD=0.075
export COMETHYL_COR_TYPE=pearson
export COMETHYL_DEEP_SPLIT=2
export COMETHYL_MIN_MODULE_SIZE=100
export COMETHYL_MERGE_CUT_HEIGHT=0.25

JOB=$(sbatch --parsable \
    --partition=low \
    --mem=256G \
    --time=24:00:00 \
    --cpus-per-task=4 \
    --export=ALL \
    --job-name=comethyl-cov15 \
    --output="${COMETHYL_SCRATCH}/02_prelim/logs/%x-%j.out" \
    --error="${COMETHYL_SCRATCH}/02_prelim/logs/%x-%j.err" \
    "$SCRIPT_DIR/run_prelim.sh")

echo "submitted job $JOB"
echo "results: $DEST"
echo "logs: ${COMETHYL_SCRATCH}/02_prelim/logs/comethyl-cov15-${JOB}.{out,err}"
squeue -j "$JOB" -o '%.18i %.9P %.20j %.2t %.10M %.6D %R' || true
