#!/usr/bin/env bash
# Install comethyl and missing dependencies for the prenatal prelim run.
#
# Usage (login node is fine; this does not read the CpG reports):
#   bash /home/yfzlin/prenatal_exposure_model-comethyl/02_prelim/setup_env.sh
#
# Packages install into COMETHYL_LIB (see config.sh). The R/4.4.2 module
# already provides most Bioconductor imports.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$SCRIPT_DIR/config.sh"

mkdir -p "$COMETHYL_LIB" "$COMETHYL_OUT" "$COMETHYL_CACHE" "$COMETHYL_TMP" \
    "$COMETHYL_SCRATCH/02_prelim/logs"

set +e
# shellcheck disable=SC1091
source /etc/profile.d/modules.sh
set -e
module load R/4.4.2

export R_LIBS_USER="$COMETHYL_LIB"
export R_LIBS="$COMETHYL_LIB"
export XDG_CACHE_HOME="$COMETHYL_CACHE"
export TMPDIR="$COMETHYL_TMP"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export Ncpus="${Ncpus:-1}"

echo "R:           $(command -v R)"
echo "R_LIBS_USER: $R_LIBS_USER"
echo "cache:       $XDG_CACHE_HOME"
echo "scratch:     $COMETHYL_SCRATCH"

Rscript --vanilla - <<'EOF'
lib <- Sys.getenv("R_LIBS_USER")
if (!nzchar(lib)) stop("R_LIBS_USER is empty")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
message("Library paths:")
message(paste("  ", .libPaths(), collapse = "\n"))

ncpus <- as.integer(Sys.getenv("Ncpus", "1"))
if (is.na(ncpus) || ncpus < 1L) ncpus <- 1L

cran_bioc <- c(
    "WGCNA",
    "ggdendro",
    "R.devices",
    "rlist",
    "rGREAT",
    "sva",
    "org.Mm.eg.db",
    "TxDb.Mmusculus.UCSC.mm10.knownGene"
)
BiocManager::install(
    cran_bioc,
    lib = lib,
    ask = FALSE,
    update = FALSE,
    Ncpus = ncpus
)

BiocManager::install(
    "cemordaunt/comethyl",
    lib = lib,
    ask = FALSE,
    update = FALSE,
    Ncpus = ncpus
)

needed <- c("comethyl", "WGCNA", "ggdendro", "R.devices", "rlist",
            "rGREAT", "sva", "bsseq", "dmrseq", "annotatr", "tidyverse",
            "openxlsx")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
    stop("Still missing after install: ", paste(missing, collapse = ", "))
}
message("comethyl ", as.character(utils::packageVersion("comethyl")), " is ready.")
EOF

echo "Environment setup finished."
echo "Next: sbatch $SCRIPT_DIR/run_prelim.sh"
