# Reproducibility Notes — Imir et al. resubmission

**Date:** 2026-12-10
**Repo:** https://github.com/GreshamLab/Quiescence_Candida_albicans
**Environment:** R 4.5.1, Bioconductor 3.22, macOS arm64

## What was done

The goal was to clone the repository and verify that all analysis code runs
end-to-end before resubmission of "Quiescence improves *Candida albicans*
survival of fungicidal drug exposure" (Imir et al.).

### 1. Dependency audit

All 22 Rmd files were scanned for package dependencies and hardcoded paths.
No hardcoded absolute paths were found. All data loading uses a relative
`data_path()` helper keyed to `params$data_dir: "data"`.

Packages required (32 total across CRAN, Bioconductor, GitHub):
- CRAN: tidyverse, readxl, patchwork, emmeans, data.table, cowplot, ggrepel,
  ggtext, ggpubr, gplots, gridExtra, RColorBrewer, viridis, magrittr,
  dendextend, png, wordcloud, devtools, pheatmap, magick
- Bioconductor: DESeq2, clusterProfiler, ComplexHeatmap, circlize, vsn,
  org.Calbicans.eg.db, AnnotationForge, pathview
- Flow cytometry: flowCore, flowWorkspace, openCyto, CytoExploreR

### 2. Package installation

`install_packages.R` was written and committed to the repo. It installs all
missing packages and prints a load-check table (version + OK/MISSING) for
all 32 packages.

Note: clusterProfiler 4.18.4 is the current version for Bioconductor 3.22
(R 4.5.1). The README states >= 4.20 is required, but all Rmd files rendered
successfully with 4.18.4.

### 3. Environment pinned with renv

`renv::init()` and `renv::snapshot()` were run to create `renv.lock`,
pinning all 300 packages (including R version 4.5.1). Restore with:

    renv::restore()

### 4. Rendering results

All 22 Rmd files render successfully. Notes per file:

| File | Status | Notes |
|------|--------|-------|
| Figure_1/Figure_1_yield_vs_glucose.Rmd | OK | |
| Figure_1/Figure_1_growth_and_residual_glucose.Rmd | OK | |
| Figure_1/Figure_1_bud_index_and_DNA_content.Rmd | OK | |
| Figure_4/Figure_4_RNAseq_timecourse.Rmd | OK | Bug fixed (see below) |
| Figure_4/dimension_reduction_media-effect.Rmd | OK | Bugs fixed (see below) |
| Figure_5/Figure_5_isolate_drug_response_proliferative_vs_quiescent.Rmd | OK | |
| Figure_5/Figure_5_micafungin_clinical_isolates_dose_response.Rmd | OK | |
| Figure_6/Figure_6_TFKO_RNAseq.Rmd | OK | |
| Figure_6/Figure_6_TFKO_viability_screen.Rmd | OK | |
| Figure_6/Figure_6_TFKO_viability_validation.Rmd | OK | |
| Figure_6/Figure_6_TFKO_micafungin_proliferative.Rmd | OK | |
| Figure_6/Figure_6_TFKO_micafungin_quiescent.Rmd | OK | |
| Supplementary_Figure_01/Supplementary_Figure_01_cell_cluster_composition.Rmd | OK | |
| Supplementary_Figure_03/Supplementary_Figure_03_percoll_pixel_intensity.Rmd | OK | |
| Supplementary_Figure_08/Supplementary_Figure_08_genes_of_interest.Rmd | OK | |
| Supplementary_Figure_09/Supplementary_Figure_09_temporal_cluster_ORA.Rmd | OK | |
| Supplementary_Figure_09/geneset_analysis_figure2.Rmd | OK | Bugs fixed (see below) |
| Supplementary_Figure_15/Supplementary_Figure_15_heat_killing_viability_controls.Rmd | OK | |
| Supplementary_Figures_16-21/Supplementary_Figures_16-21_antifungal_PI_SYTO9_gating.Rmd | OK | |
| Supplementary_Figure_22/Supplementary_Figure_22_Figure6A_PI_SYTO9_gating.Rmd | OK | FCS gating skipped (raw files on HPC; graceful fallback built in) |
| Supplementary_Figure_23/Supplementary_Figure_23_TFKO_viability_screen.Rmd | OK | FCS gating skipped (raw files on HPC; graceful fallback built in) |
| Supplementary_Figure_24/Supplementary_Figure_24_TFKO_viability_validation.Rmd | OK | |

Figures with no Rmd (microscopy images only, no code):
Figure_2, Figure_3, Figure_TFBS_motif_enrichment,
Supplementary_Figures 02, 04–07, 10–14.

### 5. Bugs fixed and committed

**Commit 7840101** — `Figure_4/Figure_4_RNAseq_timecourse.Rmd`
`ComplexHeatmap` with `use_raster = TRUE` requires a bitmap PNG device
(X11/cairo) that is unavailable in non-interactive batch mode on macOS without
XQuartz. Changed to `use_raster = FALSE`; heatmap output is otherwise identical.

**Commit 034cfb3** — `Figure_4/dimension_reduction_media-effect.Rmd`
- Undefined variable: `cluster_annotation` (never defined) → corrected to
  `ann_row` (the variable actually created earlier in the script).
- Rownames length mismatch: Locus names were taken from `combined_results`
  before `complete.cases()` filtering, but the matrix had already had NA rows
  removed, causing a dimension mismatch. Fixed by saving Locus names before
  dropping the column and applying the same NA filter to both.

**Commit 034cfb3** — `Supplementary_Figure_09/geneset_analysis_figure2.Rmd`
- `install.packages("./org.Calbicans.eg.db", ...)` attempted to install from
  a local source directory that does not exist in this folder. Commented out
  (package is already installed).
- `data_filepath` was `"data/"` but the cluster gene files
  (`cluster_1_genes.txt` … `cluster_8_genes.txt`) and DESeq2 results are
  written to `Figure_4/` by `dimension_reduction_media-effect.Rmd`. Corrected
  to `"../Figure_4/"`.

### 6. Data availability

Raw FCS files for flow cytometry (Supplementary Figures 22–23 and parts of
Figure 6) are stored on the NYU HPC at `/scratch/obi203/data/Cytek Flow
Cytometry`. These are not distributed with the repo. The affected Rmd files
have graceful fallbacks (`eval = fcs_available`) and render fully without them,
skipping only the raw-gating panels.

RNA-seq raw reads are available at SRA accession PRJNA1271226. All downstream
processed data needed to reproduce figures is bundled in each figure's `data/`
directory.
