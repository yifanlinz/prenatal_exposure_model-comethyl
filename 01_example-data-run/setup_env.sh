#!/usr/bin/env bash
# Install comethyl and the few dependencies missing from the Farm R/4.4.2 module.
#
# Usage (login node is fine; this does not download the example data):
#   bash /home/yfzlin/prenatal_exposure_model-comethyl/01_example-data-run/setup_env.sh
#
# The cluster module already provides R 4.4.2 and most of the Bioconductor
# stack comethyl imports (bsseq, dmrseq, annotatr, GenomicRanges, tidyverse,
# openxlsx, cowplot). This script installs the rest into COMETHYL_LIB on
# scratch, then installs cemordaunt/comethyl from GitHub the way the package
# README does.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$SCRIPT_DIR/config.sh"

mkdir -p "$COMETHYL_LIB" "$COMETHYL_DATA" "$COMETHYL_OUT" \
    "$COMETHYL_CACHE" "$COMETHYL_TMP" \
    "$COMETHYL_SCRATCH/01_example-data-run/logs"

# Non-interactive shells (and sbatch) do not load modules on their own.
# modules.sh purges the current stack and then calls `conda deactivate`,
# which returns 127 once conda has been removed. Ignore that status.
set +e
# shellcheck disable=SC1091
source /etc/profile.d/modules.sh
set -e
module load R/4.4.2

# The modulefile points R_LIBS_USER at $HOME. Override that after module load.
export R_LIBS_USER="$COMETHYL_LIB"
export R_LIBS="$COMETHYL_LIB"
export XDG_CACHE_HOME="$COMETHYL_CACHE"
export TMPDIR="$COMETHYL_TMP"
# The login node rejects the 128 OpenBLAS threads this R build starts by
# default (pthread_create: Resource temporarily unavailable). One thread
# also keeps a parallel install from exhausting the process limit.
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export Ncpus="${Ncpus:-1}"

echo "R:           $(command -v R)"
echo "R_LIBS_USER: $R_LIBS_USER"
echo "cache:       $XDG_CACHE_HOME"

Rscript --vanilla - <<'EOF'
lib <- Sys.getenv("R_LIBS_USER")
if (!nzchar(lib)) stop("R_LIBS_USER is empty")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
message("Library paths:")
message(paste("  ", .libPaths(), collapse = "\n"))

ncpus <- as.integer(Sys.getenv("Ncpus", "4"))
if (is.na(ncpus) || ncpus < 1L) ncpus <- 1L

# update = FALSE so BiocManager does not try to upgrade packages that live
# in the read-only module library on CVMFS.
cran_bioc <- c(
    "WGCNA",       # CRAN; pulls impute, dynamicTreeCut, fastcluster
    "ggdendro",    # CRAN
    "R.devices",   # CRAN
    "rlist",       # CRAN
    "rGREAT",      # Bioconductor
    "sva",         # Bioconductor
    "org.Hs.eg.db",
    "TxDb.Hsapiens.UCSC.hg38.knownGene"
)
BiocManager::install(
    cran_bioc,
    lib = lib,
    ask = FALSE,
    update = FALSE,
    Ncpus = ncpus
)

# README install path. BiocManager accepts a GitHub "user/repo" spec.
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
echo "Next: sbatch $SCRIPT_DIR/run_example.sh"
