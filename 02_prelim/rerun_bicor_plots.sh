#!/usr/bin/env bash
# Re-run bicor scenario A plots/modules using existing Soft_Power + Modules
# from run_minSize100_deepSplit1_bicor (skip soft-power rebuild when possible).
#
# Restores Soft_Power.rds + Modules.rds into results root, clears plot outputs
# that must be regenerated (grey dropped; new module panels), then submits
# run_prelim.sh with scenario A params.
#
#   bash /home/yfzlin/prenatal_exposure_model-comethyl/02_prelim/rerun_bicor_plots.sh

set -euo pipefail

SCRIPT_DIR="/home/yfzlin/prenatal_exposure_model-comethyl/02_prelim"
# shellcheck disable=SC1091
source "$SCRIPT_DIR/config.sh"

OUT="$COMETHYL_OUT"
BICOR="$OUT/run_minSize100_deepSplit1_bicor"
DRY_RUN="${DRY_RUN:-0}"

mkdir -p "$OUT" "${COMETHYL_SCRATCH}/02_prelim/logs"

if [[ ! -f "$BICOR/Modules.rds" ]]; then
    echo "Missing $BICOR/Modules.rds — run full bicor network first." >&2
    exit 1
fi

echo "results: $OUT"
echo "source:  $BICOR"

echo "[1/3] Restore Soft_Power + Modules from bicor folder"
cp -f "$BICOR/Soft_Power.rds" "$OUT/Soft_Power.rds"
cp -f "$BICOR/Modules.rds" "$OUT/Modules.rds"
if [[ -f "$BICOR/Soft_Power_Plots.pdf" ]]; then
    cp -f "$BICOR/Soft_Power_Plots.pdf" "$OUT/Soft_Power_Plots.pdf"
fi
if [[ -f "$BICOR/Soft_Power_Plots.png" ]]; then
    cp -f "$BICOR/Soft_Power_Plots.png" "$OUT/Soft_Power_Plots.png"
fi

echo "[2/3] Clear plot / ME outputs to force regenerate (keep Soft_Power + Modules)"
rm -f \
    "$OUT"/Modules.bed \
    "$OUT"/Region_Dendrograms.pdf \
    "$OUT"/Region_Dendrograms-*.png \
    "$OUT"/Module_*.pdf \
    "$OUT"/Module_*.png \
    "$OUT"/Module_*.txt \
    "$OUT"/Module_*.rds \
    "$OUT"/Sample_ME_*.pdf \
    "$OUT"/Sample_ME_*.png \
    "$OUT"/Sample_ME_*.rds \
    "$OUT"/Sample_Correlation_*.pdf \
    "$OUT"/Sample_Correlation_*.png \
    "$OUT"/ME_Trait_*.pdf \
    "$OUT"/ME_Trait_*.png \
    "$OUT"/ME_Trait_*.txt \
    "$OUT"/Top_ME_*.pdf \
    "$OUT"/Top_ME_*.png \
    "$OUT"/Trait_Dendrogram.pdf \
    "$OUT"/Trait_Dendrogram.png \
    "$OUT"/Trait_Dendrogram.rds \
    "$OUT"/Best_Treatment_Hits.txt \
    "$OUT"/PARAMS.txt \
    "$OUT"/RUN_NOTES.txt \
    "$OUT"/colData_used.csv \
    "$OUT"/trait_labels.csv \
    "$OUT"/sessionInfo.txt \
    "$OUT"/*_ME_*.pdf \
    "$OUT"/*_ME_*.png \
    "$OUT"/*_Module_Methylation_*.pdf \
    "$OUT"/*_Module_Methylation_*.png \
    "$OUT"/*_Module_Meth_ME_Panel.pdf \
    "$OUT"/*_Module_Meth_ME_Panel.png \
    "$OUT"/*_Sample_Dendrogram_by_Meth.pdf \
    "$OUT"/*_Sample_Dendrogram_by_Meth.png \
    "$OUT"/Rplots.pdf

echo "[3/3] Submit bicor scenario A (resume Soft_Power + Modules)"
if [[ "$DRY_RUN" == "1" ]]; then
    echo "DRY_RUN=1: not submitting"
    exit 0
fi

JOB=$(sbatch --parsable \
    --export=ALL,COMETHYL_DEEP_SPLIT=1,COMETHYL_MIN_MODULE_SIZE=100,COMETHYL_MERGE_CUT_HEIGHT=0.25 \
    "$SCRIPT_DIR/run_prelim.sh")
echo "submitted job $JOB"
echo "logs: ${COMETHYL_SCRATCH}/02_prelim/logs/comethyl-prelim-${JOB}.{out,err}"
echo "After completion, re-archive with: bash $SCRIPT_DIR/archive_bicor_run.sh"
squeue -j "$JOB" -o '%.18i %.9P %.20j %.2t %.10M %R' || true
