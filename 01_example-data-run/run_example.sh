#!/usr/bin/env bash
# Download the comethyl CpG-cluster example and run it.
#
# The example is the male discovery cohort of GSE140730 (cord-blood WGBS,
# Bismark CpG reports), analyzed as in
# vignettes/CpG_Cluster_Analysis.Rmd of https://github.com/cemordaunt/comethyl.
#
# Submit it; do not run the full cohort on a login node. Each report is
# about 270 MB, the cohort is about 19 GB, and the network step needs a
# high-memory node for many hours.
#
#   sbatch /home/yfzlin/prenatal_exposure_model-comethyl/01_example-data-run/run_example.sh
#
# This script does not download the cohort unless you opt in. The public
# discovery-male reports are about 19 GB, and the raw WGBS FASTQs are larger
# still and are not used by comethyl.
#
#   # one report, for inspection
#   COMETHYL_MAX_SAMPLES=1 bash run_example.sh
#
#   # full discovery-male cohort, on a compute node
#   sbatch --export=ALL,COMETHYL_DOWNLOAD_COHORT=1 run_example.sh
#
# Other overrides:
#   COMETHYL_SAMPLE_INFO   existing numeric sample_info.xlsx
#   COMETHYL_SCRATCH       where the library, data, and results are stored
#
#SBATCH --job-name=comethyl-example
#SBATCH --account=ctbrowngrp
#SBATCH --partition=bmh
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=500G
#SBATCH --time=10-00:00:00
#SBATCH --output=/home/ctbrown/scratch3/2026-201a/yfzlin/prenatal_exposure_model-comethyl/01_example-data-run/logs/%x-%j.out
#SBATCH --error=/home/ctbrown/scratch3/2026-201a/yfzlin/prenatal_exposure_model-comethyl/01_example-data-run/logs/%x-%j.err

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$SCRIPT_DIR/config.sh"

mkdir -p "$COMETHYL_LIB" "$COMETHYL_DATA" "$COMETHYL_OUT" \
    "$COMETHYL_CACHE" "$COMETHYL_TMP" \
    "$COMETHYL_SCRATCH/01_example-data-run/logs"

# modules.sh ends its purge with `conda deactivate`, which is missing after
# the purge and would abort the script under `set -e`.
set +e
# shellcheck disable=SC1091
source /etc/profile.d/modules.sh
set -e
module load R/4.4.2

export R_LIBS_USER="$COMETHYL_LIB"
export R_LIBS="$COMETHYL_LIB"
export XDG_CACHE_HOME="$COMETHYL_CACHE"
export TMPDIR="$COMETHYL_TMP"
export COMETHYL_CPUS="${SLURM_CPUS_PER_TASK:-4}"
# Keep BLAS at one thread. The vignette disables WGCNA threading for this
# dataset, and the cluster R build otherwise starts 128 OpenBLAS threads.
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "job:         ${SLURM_JOB_ID:-local}"
echo "host:        $(hostname)"
echo "data:        $COMETHYL_DATA"
echo "results:     $COMETHYL_OUT"
echo "library:     $COMETHYL_LIB"
echo "cpus:        $COMETHYL_CPUS"

if [[ -z "${COMETHYL_MAX_SAMPLES}" && "${COMETHYL_DOWNLOAD_COHORT:-}" != "1" ]]; then
    echo "Refusing to download the full GSE140730 discovery-male cohort (~19 GB)."
    echo "One report:  COMETHYL_MAX_SAMPLES=1 bash $SCRIPT_DIR/run_example.sh"
    echo "Full cohort: sbatch --export=ALL,COMETHYL_DOWNLOAD_COHORT=1 $SCRIPT_DIR/run_example.sh"
    exit 1
fi

SOFT="$COMETHYL_DATA/GSE140730_family.soft.gz"
if [[ ! -s "$SOFT" ]]; then
    curl -fL --retry 5 --retry-delay 10 \
        -o "$SOFT" \
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE140nnn/GSE140730/soft/GSE140730_family.soft.gz"
fi

# Build the download list and a trait table from GEO sample characteristics.
# The public record has diagnosis, sex, study, and sample set. It does not
# include the 49-column trait table used in the paper (cell proportions,
# home ownership, and the other covariates).
python3 - "$SOFT" "$COMETHYL_DATA" "$COMETHYL_SAMPLE_SET" "$COMETHYL_SEX" "${COMETHYL_MAX_SAMPLES}" <<'PY'
import gzip, sys
from pathlib import Path

soft, data_dir, sample_set, sex, max_n = sys.argv[1:]
data = Path(data_dir)
samples = []
cur = {}
with gzip.open(soft, "rt", errors="replace") as handle:
    for line in handle:
        if line.startswith("^SAMPLE"):
            if cur:
                samples.append(cur)
            cur = {}
        elif line.startswith("!Sample_title ="):
            cur["title"] = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_geo_accession ="):
            cur["gsm"] = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_description ="):
            cur["sample_id"] = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_characteristics_ch1 ="):
            key, value = line.split("=", 1)[1].strip().split(":", 1)
            cur[key.strip()] = value.strip()
        elif line.startswith("!Sample_supplementary_file"):
            cur["filename"] = line.split("=", 1)[1].strip().rstrip().split("/")[-1]
if cur:
    samples.append(cur)

kept = [
    s for s in samples
    if s.get("sample set") == sample_set and s.get("Sex") == sex and s.get("filename")
]
kept.sort(key=lambda s: s["gsm"])
if max_n:
    kept = kept[: int(max_n)]
if not kept:
    raise SystemExit(
        f"No samples with sample set={sample_set!r} and Sex={sex!r} in {soft}"
    )

manifest = data / "download_manifest.tsv"
traits = data / "sample_traits.tsv"
with manifest.open("w") as man, traits.open("w") as tab:
    man.write("url\tdest\tfilename\n")
    tab.write(
        "filename\tgsm\ttitle\tsample_id\tdiagnosis\tstudy\t"
        "Diagnosis_ASD\tStudy_EARLI\n"
    )
    for s in kept:
        gsm = s["gsm"]
        prefix = gsm[:-3] + "nnn"
        filename = s["filename"]
        url = (
            "https://ftp.ncbi.nlm.nih.gov/geo/samples/"
            f"{prefix}/{gsm}/suppl/{filename}"
        )
        man.write(f"{url}\t{data / filename}\t{filename}\n")
        diagnosis = s.get("diagnosis", "")
        study = s.get("study", "")
        asd = "1" if diagnosis == "ASD" else "0" if diagnosis == "TD" else ""
        earli = "1" if study == "EARLI" else "0" if study else ""
        tab.write(
            "\t".join([
                filename, gsm, s.get("title", ""), s.get("sample_id", ""),
                diagnosis, study, asd, earli,
            ]) + "\n"
        )

print(f"Selected {len(kept)} {sample_set} {sex} samples")
print(f"Wrote {manifest}")
print(f"Wrote {traits}")
PY

# Download reports that are missing or not valid gzip. Four at a time.
download_one() {
    local url="$1" dest="$2"
    if [[ -s "$dest" ]] && gzip -t "$dest" 2>/dev/null; then
        echo "have $(basename "$dest")"
        return 0
    fi
    echo "get  $(basename "$dest")"
    curl -fL --retry 8 --retry-delay 15 -C - -o "${dest}.partial" "$url"
    mv "${dest}.partial" "$dest"
    gzip -t "$dest"
}
export -f download_one

# Skip the header, then url and dest.
tail -n +2 "$COMETHYL_DATA/download_manifest.tsv" \
    | cut -f1,2 \
    | xargs -P 4 -n 2 bash -c 'download_one "$1" "$2"' _

echo "Downloads finished."

export COMETHYL_TRAITS="$COMETHYL_DATA/sample_traits.tsv"
Rscript --vanilla "$SCRIPT_DIR/run_cpg_cluster_example.R"

echo "Example run finished. Results: $COMETHYL_OUT"
