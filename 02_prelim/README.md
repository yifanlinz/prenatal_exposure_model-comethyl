# Prenatal-exposure comethyl prelim

CpG-cluster comethylation analysis of the mouse lung EMSeq cohort, adapted
from `01_example-data-run` / the comethyl CpG-cluster vignette.

## Inputs

| Input | Path |
| --- | --- |
| Bismark CpG reports | `/quobyte/hgjigrp/Yifan/EMSeq_cytosine_reports` (`COMETHYL_DATA`) |
| Sample table | `02_prelim/sample_info.csv` (`COMETHYL_SAMPLE_INFO`) |
| Genome (annotation, when enabled) | `mm10` (`COMETHYL_GENOME`) |

Rebuild the sample table with:

```bash
module load R/4.4.2
Rscript 02_prelim/load_sample_tables.R
```

## How to run

```bash
bash 02_prelim/setup_env.sh          # once: install comethyl into COMETHYL_LIB
sbatch 02_prelim/run_prelim.sh       # analysis job
```

Outputs default to `$COMETHYL_SCRATCH/02_prelim/results`
(`COMETHYL_SCRATCH` defaults to `prenatal_exposure_model-comethyl/work`).

Figures are kept as PNG. Comethyl still opens a PDF, which the scripts convert
with `pdftoppm` and then delete. `Run_Summary.pdf` is the multi-page report and
is kept.

## Do traits enter the network?

**No.** Treatment / Sex / replicate are loaded into `colData` for later
module–trait correlation and plots. Network construction uses only
methylation:

1. `getCpGs(colData, ...)` — needs `colData` mainly for **sample identity**
   (rownames must match report filenames). Trait columns are carried along
   in the BSseq `pData`, but are not used to decide which CpGs/regions enter
   the network.
2. PC adjustment uses `model.matrix(~ 1, ...)` (intercept only), so traits
   are **not** protected covariates.
3. Soft power, modules, and MEs are built from adjusted region methylation
   alone.
4. Traits are used starting at `getMEtraitCor()` / Treatment follow-up plots.

## Analysis parameters

Values below are the ones hard-coded (or explicitly set) in
`run_cpg_cluster.R`. Soft-power diagnostics search up to 40 (best fit ~0.71),
but `WGCNA::blockwiseModules()` only allows power 1–30, so modules use
`soft_power_use = 30`.

| Step | Function | Parameter | Value | Role |
| --- | --- | --- | --- | --- |
| Read CpGs | `getCpGs()` | `path` | `COMETHYL_DATA` | Report dir; script `setwd`s there during load because `read.bismark` resolves basenames from `getwd()` |
| Read CpGs | `getCpGs()` | `pattern` | `CpG_report\.txt\.gz` | Report filename filter |
| Read CpGs | `getCpGs()` | `chroms` | `chr1–19`, `chrX`, `chrY`, `chrM` | Mouse chromosomes (overrides human default) |
| Read CpGs | `getCpGs()` | `BPPARAM` | `MulticoreParam(COMETHYL_CPUS)` | Parallel workers |
| Filter CpGs | `filterCpGs()` | `cov` | `2` | Min read coverage at a CpG |
| Filter CpGs | `filterCpGs()` | `perSample` | `0.75` | Fraction of samples that must meet `cov` |
| Call regions | `getRegions()` | *(package defaults)* | — | Cluster nearby CpGs into regions |
| Region QC plots | `plotRegionStats()` / `plotSDstats()` | `maxQuantile` | `0.99` | Axis/truncation for QC plots |
| Region QC plots | `plot_region_stats_integer_n()` / `plot_sd_stats_integer_n()` | `n` bins | `[k,k+1)` | Integer-aligned `n` panels (`Filtered_*_Plots_integer_n.png`); avoids empty bins from `bins=30` on integer `n` |
| Filter regions | `filterRegions()` | `covMin` | `20` | Min coverage for a region (raised from vignette `10`; ~1M regions OOMed soft-power) |
| Filter regions | `filterRegions()` | `methSD` | `0.10` | Min methylation SD across samples (raised from vignette `0.05`) |
| Soft power | `getSoftPower()` | `blockSize` | `20000` | WGCNA block size for scale-free fit |
| Modules | `getModules()` | `maxBlockSize` | `20000` | WGCNA blockwise module detection |
| Modules | `getModules()` | `nThreads` | `1` | Avoid parallel WGCNA memory spikes |
| Modules | `getModules()` | `deepSplit` | env `COMETHYL_DEEP_SPLIT` (default `2`) | 0–4; A=`1`; B/C=`2` |
| Modules | `getModules()` | `minModuleSize` | env `COMETHYL_MIN_MODULE_SIZE` (default `150`) | Scenario B default; A=`100`, C=`200` |
| Modules | `getModules()` | `mergeCutHeight` | env `COMETHYL_MERGE_CUT_HEIGHT` (default `0.25`) | Merge similar modules (vignette default `0.1`) |
| Region dendro | `plotRegionDendro()` | colors | strip `\\.N` | WGCNA recycled labels (`peachpuff.2`) are not valid R colors; sanitized for plotting only |
| Region meth | `getRegionMeth()` | — | — | Region × sample methylation matrix |
| PCs | `getPCs()` | `mod` | `~ 1` | Design for PC estimation (no traits) |
| Adjust meth | `adjustRegionMeth()` | `PCs` | from `getPCs()` | Regress out technical PCs |
| Sample dendro | `getDendro()` | `distance` | `euclidean` | Sample clustering on adjusted meth |
| Soft power | `getSoftPower()` | `corType` | `bicor` | Scale-free soft-threshold search |
| Soft power | `getSoftPower()` | `powerVector` | `1:20, 22…40` | Extended past vignette `1:20` (fit at 20 was ~0.25) |
| Soft power | `getSoftPower()` | `powerEstimate` | **data-driven** | Diagnostic only; see `Soft_Power.rds` |
| Modules | `getModules()` | `power` | `30` (`soft_power_use`) | Soft-threshold for the network; WGCNA cap is 30 (diagnostic fit at 40 is better but unusable here) |
| Modules | `getModules()` | `corType` | `bicor` | Correlation for adjacency |
| Module dendro / cor | `getDendro()` / `getCor()` | `distance` / `corType` | `bicor` | Module and sample ME relationships |
| Module–trait cor | `getMEtraitCor()` | `corType` | `bicor` | ME vs `colData` traits |
| Best treatment hits | `Best_Treatment_Hits.txt` | rule | min `p`, non-grey | Per trait: `Treatment` (ordinal) + `Treatment_WF` / `_HDM` / `_WFHDM` (vs PBS); PBS is reference / omitted level |
| Module–trait cor | `getCor(..., y = colData)` | `robustY` | `FALSE` | Trait dendrogram input |
| Top ME–trait heatmap | `plotMEtraitCor()` | `topOnly` | `TRUE` | Compact heatmap of strongest hits |
| Annotation / enrichment | local `rGREAT::great()` (scenario A script) | `genome` | `mm10` | Prefer `run_enrichment_scenarioA.sh` — Stanford GREAT web API currently broken with comethyl/`submitGreatJob` |
| Enrichment ontologies | OrgDb GO (+ optional MPO GMT) | ontologies | GO MF/BP/CC + Mouse Phenotype if GMT fetches | Human Phenotype omitted for this mouse lung study |

### Trait encoding (for later correlation only)

| Column in `colData` | Encoding |
| --- | --- |
| `Sex_M` | `1` = male, `0` = female |
| `Treatment_WF` / `_HDM` / `_WFHDM` | Indicators; PBS is the reference |
| `Treatment` | Ordinal `0–3` = PBS, WF, HDM, WFHDM |
| `Age_days` | Numeric; dropped if constant (all 15 here) |

`Replicate_id` is not used as a trait. Plot labels use `Label` =
`Sample_id` + `_` + annotation treatment (e.g. `HJD200_PBS1`, `HJD218_HDM+WF1`).

Constant trait columns are removed before network/trait steps.

## Section 10 vs this README

They are different:

- **`RUN_NOTES.txt`** (written at the end of each job): short per-run
  summary — date, sample count, traits kept, soft-power estimate, module
  names, top Treatment module. Useful for that result folder.
- **This README**: human documentation of intended paths and analysis
  parameters. It is not regenerated by the job.

## Current script sections

1. Startup / paths  
2. Build numeric `colData` from `sample_info.csv`  
3. Read and filter CpGs  
4. Call and filter regions  
5. Methylation, PCs, soft power, modules  
6. Module / sample ME structure  
7. Module–trait correlations  
8. Treatment follow-up plots  
9. Annotation / enrichment — opt-in (`COMETHYL_RUN_ENRICHMENT=1`); scenario A helper: `run_enrichment_scenarioA.sh`  
10. Write `colData_used.csv`, `trait_labels.csv`, `RUN_NOTES.txt`, `sessionInfo.txt`

## Where the results are

`02_prelim/results` is a symlink to Hive group storage and is not tracked in git:
`/quobyte/hgjigrp/Yifan/prenatal_exposure_model-comethyl_results/02_prelim/`
(readable by members of `hgjigrp`).
