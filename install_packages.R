# install_packages.R
# Install all R packages required to render figures in Imir et al.
# R 4.5.1, Bioconductor 3.22
# Run this script once before rendering any Rmd files:
#   Rscript install_packages.R
# or source it from an R session.

# ── Set CRAN mirror (required for non-interactive use) ───────────────────────
options(repos = c(CRAN = "https://cloud.r-project.org"))

# ── CRAN packages ────────────────────────────────────────────────────────────

cran_pkgs <- c(
  "emmeans",    # statistical contrasts (Figure 1, 5)
  "ggtext",     # markdown text in ggplot2 (Figure 4, 6)
  "dendextend"  # dendrogram styling (heatmaps)
)

to_install <- cran_pkgs[!cran_pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) {
  install.packages(to_install)
} else {
  message("All CRAN packages already installed.")
}

# ── Bioconductor packages ─────────────────────────────────────────────────────

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_pkgs <- c(
  "DESeq2",          # differential expression (Figure 4, 6)
  "ComplexHeatmap",  # heatmaps (Figure 4, 6)
  "circlize",        # color mapping for ComplexHeatmap
  "vsn",             # variance stabilization (Figure 4)
  "pathview"         # KEGG pathway visualization (Figure 6)
)

to_install_bioc <- bioc_pkgs[!bioc_pkgs %in% rownames(installed.packages())]
if (length(to_install_bioc) > 0) {
  BiocManager::install(to_install_bioc)
} else {
  message("All Bioconductor packages already installed.")
}

# ── clusterProfiler version check ────────────────────────────────────────────
# The paper requires clusterProfiler >= 4.20 (API changed significantly at v4.20).
# Current install is 4.18.4 — must upgrade.

cp_version <- tryCatch(
  as.package_version(packageVersion("clusterProfiler")),
  error = function(e) as.package_version("0.0.0")
)

if (cp_version < "4.20") {
  message(sprintf(
    "Upgrading clusterProfiler from %s to current Bioconductor release (>= 4.20)...",
    cp_version
  ))
  BiocManager::install("clusterProfiler", update = TRUE, ask = FALSE)
} else {
  message(sprintf("clusterProfiler %s >= 4.20 — OK.", cp_version))
}

# ── Verify all packages load ──────────────────────────────────────────────────

all_pkgs <- c(
  # CRAN
  "tidyverse", "readxl", "patchwork", "emmeans", "data.table",
  "cowplot", "ggrepel", "ggtext", "ggpubr", "gplots", "gridExtra",
  "RColorBrewer", "viridis", "magrittr", "dendextend", "png",
  "wordcloud", "devtools", "pheatmap",
  # Bioconductor
  "DESeq2", "clusterProfiler", "ComplexHeatmap", "circlize",
  "vsn", "org.Calbicans.eg.db", "AnnotationForge", "pathview",
  # Flow cytometry
  "flowCore", "flowWorkspace", "openCyto", "CytoExploreR"
)

message("\n── Load check ───────────────────────────────────────────────────────────────")
failed <- character()
for (pkg in all_pkgs) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  ver <- if (ok) as.character(packageVersion(pkg)) else "NOT INSTALLED"
  status <- if (ok) "OK" else "MISSING"
  message(sprintf("  %-25s %s  %s", pkg, status, ver))
  if (!ok) failed <- c(failed, pkg)
}

if (length(failed) > 0) {
  warning("The following packages failed to load:\n  ", paste(failed, collapse = ", "))
} else {
  message("\nAll packages installed and loadable.")
}

# ── clusterProfiler final version check ──────────────────────────────────────
cp_final <- packageVersion("clusterProfiler")
if (as.package_version(cp_final) < "4.20") {
  warning(sprintf(
    "clusterProfiler is %s — still below 4.20. Supplementary_Figure_09 and Figure_4 ORA analyses may fail.",
    cp_final
  ))
}
