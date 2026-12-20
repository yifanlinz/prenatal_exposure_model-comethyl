#!/usr/bin/env bash
# Finalize a comethyl module-run folder into the layout:
#
#   <run>/
#     QC/                         soft-power + QC_Report.pdf
#     modules/M01_<color>/        dendro, Meth/ME panel, Treatment/Sex plots
#     gsea/M01_<color>/           GREAT FDR + nominal tables/plots + gene lists
#     Sig_Modules_ME_Trait_Heatmap.png
#     Significant_Module_Associations.txt
#     Module_Discoveries_ID_map.txt
#     Module_Discoveries.pdf
#     (network core: Modules.rds, Soft_Power.rds, ME_Trait_*, meth, …)
#
# Also deletes non-significant per-module panel/dendro dumps at run root.
#
#   COMETHYL_PLOT_RUN=run_covMin15_methSD075_minSize100_deepSplit2 \
#     bash 02_prelim/finalize_run_layout.sh
#
# Optional: SKIP_GSEA_WAIT=1 to reorg without waiting for enrichment files.
#           DELETE_NONSIG_PANELS=1 (default) remove root-level non-sig panels.

set -euo pipefail

SCRIPT_DIR="/home/yfzlin/prenatal_exposure_model-comethyl/02_prelim"
# shellcheck disable=SC1091
source "$SCRIPT_DIR/config.sh"

RUN_NAME="${COMETHYL_PLOT_RUN:?Set COMETHYL_PLOT_RUN to the run folder name}"
# If COMETHYL_OUT already is the run dir, use it; else append RUN_NAME
if [[ "$(basename "$COMETHYL_OUT")" == "$RUN_NAME" ]]; then
    RUN="$COMETHYL_OUT"
else
    RUN="$COMETHYL_OUT/$RUN_NAME"
fi
P_CUT="${COMETHYL_SIG_P:-0.05}"
DELETE_NONSIG_PANELS="${DELETE_NONSIG_PANELS:-1}"

if [[ ! -d "$RUN" ]]; then
    echo "Missing run folder: $RUN" >&2
    exit 1
fi
cd "$RUN"
echo "finalize: $RUN"

mkdir -p QC modules gsea

# ---- R env ----
set +e
# shellcheck disable=SC1091
source /etc/profile.d/modules.sh
set -e
module load R/4.4.2
export R_LIBS_USER="$COMETHYL_LIB"
export R_LIBS="$COMETHYL_LIB"
export COMETHYL_LIB
# Helpers expect COMETHYL_OUT = results root + COMETHYL_PLOT_RUN = folder name
export COMETHYL_OUT="$(dirname "$RUN")"
export COMETHYL_PLOT_RUN="$(basename "$RUN")"
export COMETHYL_SIG_P="$P_CUT"
export COMETHYL_SAMPLE_INFO="${COMETHYL_SAMPLE_INFO:-$SCRIPT_DIR/sample_info.csv}"
export COMETHYL_SCRIPTS="$SCRIPT_DIR"

# ---- Soft-power fit table ----
echo "[1/6] Soft-power fit + QC assets"
Rscript --vanilla - <<'RS'
sft <- readRDS("Soft_Power.rds")
used <- 30L
fit <- sft$fitIndices
row <- fit[fit$Power == used, , drop = FALSE]
out <- c(
  paste0("power_auto_estimate: ", sft$powerEstimate),
  paste0("power_used: ", used),
  paste0("SFT.R.sq_at_used: ", if (nrow(row)) signif(row$SFT.R.sq[[1]], 4) else "NA"),
  paste0("mean.k_at_used: ", if (nrow(row)) signif(row$mean.k.[[1]], 4) else "NA"),
  "",
  "fitIndices (selected powers):"
)
want <- c(10L, 20L, 24L, 28L, 30L, 36L, 40L)
sub <- fit[fit$Power %in% want, c("Power", "SFT.R.sq", "mean.k."), drop = FALSE]
con <- file("QC/Soft_Power_fit.txt", open = "wt")
writeLines(out, con)
write.table(sub, con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)
message("[qc] Wrote QC/Soft_Power_fit.txt")
RS

# Soft-power plot into QC/
if [[ -f Soft_Power_Plots.png ]]; then
    cp -f Soft_Power_Plots.png QC/Soft_Power_Plots.png
elif [[ -f Soft_Power_Plots.pdf ]]; then
    pdftoppm -png -r 150 Soft_Power_Plots.pdf QC/Soft_Power_Plots
    if [[ -f QC/Soft_Power_Plots-1.png ]]; then
        mv -f QC/Soft_Power_Plots-1.png QC/Soft_Power_Plots.png
    fi
fi
python3 "$SCRIPT_DIR/make_qc_report_pdf.py" "$RUN"

# ---- Sig associations + heatmap ----
echo "[2/6] Significant modules + ME–trait heatmap"
Rscript --vanilla "$SCRIPT_DIR/plot_sig_me_trait_heatmap.R"

# ---- ID map (M01…) ----
echo "[3/6] Module ID map + figure folders"
python3 - <<'PY'
import csv
import re
from collections import defaultdict
from pathlib import Path

run = Path(".")
sig = list(csv.DictReader(open("Significant_Module_Associations.txt"), delimiter="\t"))
by = defaultdict(list)
for r in sig:
    by[r["module"]].append(r)
mods = sorted(by, key=lambda m: min(float(x["p"]) for x in by[m]))

# region counts from Modules.bed
counts = defaultdict(int)
bed = run / "Modules.bed"
if bed.exists():
    for line in bed.open():
        if not line.strip() or line.startswith("track"):
            continue
        name = line.split("\t")[3]
        m = re.search(r"_([A-Za-z0-9]+)$", name)
        if m:
            counts[m.group(1)] += 1

rows = []
for i, color in enumerate(mods, 1):
    mid = f"M{i:02d}"
    folder = f"{mid}_{color}"
    n = counts.get(color, "")
    traits = ",".join(
        f"{h['trait']}:{float(h['bicor']):+.3f}:{float(h['p']):.4g}" for h in by[color]
    )
    min_p = min(float(h["p"]) for h in by[color])
    rows.append((mid, color, folder, n, traits, min_p))
    (run / "modules" / folder).mkdir(parents=True, exist_ok=True)
    (run / "gsea" / folder).mkdir(parents=True, exist_ok=True)

with open("Module_Discoveries_ID_map.txt", "w") as fh:
    fh.write("module_id\twgcna_color\tfolder\tn_regions\tsig_traits\tmin_p\n")
    for mid, color, folder, n, traits, min_p in rows:
        fh.write(f"{mid}\t{color}\t{folder}\t{n}\t{traits}\t{min_p:.6g}\n")
print(f"mapped {len(rows)} modules")
PY

# ---- Generate / move module figures into modules/ ----
echo "[4/6] Sig-module figures → modules/"
# Plot missing treatment/sex into run root first (existing helper), then move
Rscript --vanilla "$SCRIPT_DIR/plot_sig_module_figures.R" || true

while IFS=$'\t' read -r mid color folder n_regions traits min_p; do
    [[ "$mid" == "module_id" ]] && continue
    dest="modules/$folder"
    mkdir -p "$dest"
    for stem in \
        "${color}_Sample_Dendrogram_by_Meth" \
        "${color}_Module_Meth_ME_Panel" \
        "${color}_ME_Treatment_Dotplot" \
        "${color}_ME_Sex_M_Scatterplot"
    do
        for ext in png pdf; do
            if [[ -f "${stem}.${ext}" ]]; then
                mv -f "${stem}.${ext}" "$dest/"
            fi
        done
    done
    # rename to drop color prefix clutter? keep color-prefixed names for now
    echo "  $dest"
done < Module_Discoveries_ID_map.txt

# ---- Move GSEA artifacts into gsea/ (whatever is ready) ----
echo "[5/6] GSEA artifacts → gsea/ (available now)"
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

# Convert leftover enrichment PDFs inside gsea to PNG and drop PDFs
if command -v pdftoppm >/dev/null; then
    find gsea -name '*.pdf' -print0 | while IFS= read -r -d '' pdf; do
        png="${pdf%.pdf}.png"
        [[ -f "$png" ]] && { rm -f "$pdf"; continue; }
        stem="${pdf%.pdf}"
        pdftoppm -png -r 150 "$pdf" "$stem" || true
        if [[ -f "${stem}-1.png" ]]; then
            mv -f "${stem}-1.png" "$png"
        fi
        [[ -f "$png" ]] && rm -f "$pdf"
    done
fi

# ---- Delete non-sig root-level module panels/dendros ----
if [[ "$DELETE_NONSIG_PANELS" == "1" ]]; then
    echo "[5b] Removing non-sig root-level module panels/dendros"
    mapfile -t SIG_COLORS < <(awk -F'\t' 'NR>1{print $2}' Module_Discoveries_ID_map.txt)
    is_sig() {
        local c="$1"
        for s in "${SIG_COLORS[@]}"; do
            [[ "$s" == "$c" ]] && return 0
        done
        return 1
    }
    shopt -s nullglob
    for f in *_Module_Meth_ME_Panel.png *_Module_Meth_ME_Panel.pdf \
             *_Sample_Dendrogram_by_Meth.png *_Sample_Dendrogram_by_Meth.pdf \
             *_ME_Treatment_Dotplot.png *_ME_Treatment_Dotplot.pdf \
             *_ME_Sex_M_Scatterplot.png *_ME_Sex_M_Scatterplot.pdf; do
        base="${f%%_Module_*}"
        base="${base%%_Sample_*}"
        base="${base%%_ME_*}"
        # Extract color: everything before _Module / _Sample / _ME
        color="$f"
        color="${color%_Module_Meth_ME_Panel.png}"
        color="${color%_Module_Meth_ME_Panel.pdf}"
        color="${color%_Sample_Dendrogram_by_Meth.png}"
        color="${color%_Sample_Dendrogram_by_Meth.pdf}"
        color="${color%_ME_Treatment_Dotplot.png}"
        color="${color%_ME_Treatment_Dotplot.pdf}"
        color="${color%_ME_Sex_M_Scatterplot.png}"
        color="${color%_ME_Sex_M_Scatterplot.pdf}"
        if ! is_sig "$color"; then
            rm -f "$f"
        fi
    done
    shopt -u nullglob
fi

# ---- Discoveries PDF ----
echo "[6/6] Module_Discoveries.pdf"
python3 "$SCRIPT_DIR/make_module_discoveries_pdf.py" "$RUN"

echo "Done."
echo "  QC:       $RUN/QC/"
echo "  modules:  $RUN/modules/"
echo "  gsea:     $RUN/gsea/"
echo "  PDF:      $RUN/Module_Discoveries.pdf"
ls modules | wc -l | awk '{print "  module folders:", $1}'
ls gsea | wc -l | awk '{print "  gsea folders:", $1}'
find gsea -name '*_Module_Enrichment_nominal.txt' | wc -l | awk '{print "  gsea nominal tables ready:", $1}'
