#!/usr/bin/env bash
# Rebuild scenario A network with bicor adjacency (soft-power + modules).
#
# Archives the old Pearson Soft_Power cache, clears module/ME outputs in the
# results root (so they are not resumed), then submits run_prelim.sh with
# scenario A params: deepSplit=1, minModuleSize=100, mergeCutHeight=0.25.
#
#   bash /home/yfzlin/prenatal_exposure_model-comethyl/02_prelim/rerun_bicor_scenarioA.sh
#
# Dry-run (archive/clean only, no sbatch):
#   DRY_RUN=1 bash .../rerun_bicor_scenarioA.sh

set -euo pipefail

SCRIPT_DIR="/home/yfzlin/prenatal_exposure_model-comethyl/02_prelim"
# shellcheck disable=SC1091
source "$SCRIPT_DIR/config.sh"

OUT="${COMETHYL_OUT}"
STALE="${OUT}/_stale_softpower_pearson_$(date +%Y%m%d)"
DRY_RUN="${DRY_RUN:-0}"

mkdir -p "$OUT" "$STALE" "${COMETHYL_SCRATCH}/02_prelim/logs"

echo "results:  $OUT"
echo "archive:  $STALE"
echo "dry_run:  $DRY_RUN"

# Pearson soft-power must not be resumed after switching corType to bicor.
echo "[1/3] Archiving Pearson Soft_Power*"
for f in Soft_Power.rds Soft_Power_Plots.pdf Soft_Power_Plots.png; do
    if [[ -e "$OUT/$f" ]]; then
        mv -f "$OUT/$f" "$STALE/"
        echo "  moved $f -> $STALE/"
    fi
done

# Rebuild modules + ME/trait plots in results root. Prior Pearson networks
# remain in run_minSize*/ attempt folders.
echo "[2/3] Clearing module / ME outputs in results root"
rm -f \
    "$OUT"/Modules.rds \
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
    "$OUT"/*_Module_Methylation_*.png

echo "[3/3] Submit scenario A (bicor adjacency)"
if [[ "$DRY_RUN" == "1" ]]; then
    echo "DRY_RUN=1: not submitting. Would run:"
    echo "  sbatch --export=ALL,COMETHYL_DEEP_SPLIT=1,COMETHYL_MIN_MODULE_SIZE=100,COMETHYL_MERGE_CUT_HEIGHT=0.25 \\"
    echo "    $SCRIPT_DIR/run_prelim.sh"
    exit 0
fi

JOB=$(sbatch --parsable \
    --export=ALL,COMETHYL_DEEP_SPLIT=1,COMETHYL_MIN_MODULE_SIZE=100,COMETHYL_MERGE_CUT_HEIGHT=0.25 \
    "$SCRIPT_DIR/run_prelim.sh")
echo "submitted job $JOB"
echo "logs: ${COMETHYL_SCRATCH}/02_prelim/logs/comethyl-prelim-${JOB}.{out,err}"
squeue -j "$JOB" -o '%.18i %.9P %.20j %.2t %.10M %R' || true
