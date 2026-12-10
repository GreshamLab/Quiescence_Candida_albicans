# Export per-event PI/SYTO9 values and per-sample gate counts for the PI/SYTO9 figures
# (Supplementary Figures 15, 16-21, 22, 23 and 24; the Figure 6 viability panels use the same FCS files
# as Supplementary Figures 22-24).
#
# The raw FCS files are not distributed. This script writes, for every FCS file behind these figures,
#   <figure folder>/data/events/<FCS name>.csv.gz   one row per recorded event:
#       PI          YG4-A, raw instrument units, rounded to the nearest integer
#       SYTO9       the SYTO9 detector of that experiment (B12-A, B7-A or B3-A), raw units, rounded
#       population  the gate the event ends up in: not_Cells, Cells_not_single, Single_ungated,
#                   Live_cells or Dead_cells (Live_cells and Dead_cells are children of Single_cells).
#                   Where the Live and Dead polygons overlap (mainly the amphotericin B template),
#                   events inside both are labelled Live_and_Dead and are counted in both gates, as
#                   CytoExploreR does.
#   <figure folder>/data/events/gate_counts.csv     one row per FCS file: sample metadata, event counts
#       per gate, Live/Dead % of single cells, viability = Live / (Live + Dead), and the published
#       value the counts were checked against.
#
# Gating is the same as in Supplementary_Figure_22_Figure6A_PI_SYTO9_gating.Rmd: the saved CytoExploreR
# gatingTemplates are applied after the flowJo arcsinh transform (T = 262144, M = 4.5, A = 0). Gates are
# applied to the unrounded values; the population column therefore stays valid after rounding.
# Checks: for Supplementary Figures 22-24 the recomputed Live/Dead counts must equal the saved counts
# (the script stops if any sample differs by more than one event). For Supplementary Figures 15, 16 and 18 the recomputed % of single
# cells is compared with the percentage printed in the figure and the difference is reported in
# gate_counts.csv; the saved templates do not reproduce every published gate exactly (see the READMEs).
#
# Run from the repository root (R 4.6.1; packages data.table and sp):
#   Rscript flow_cytometry_export/export_PI_SYTO9_events.R ["/path/to/Cytek Flow Cytometry"]
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
fcs_root <- if (length(args)) args[1] else "/scratch/obi203/data/Cytek Flow Cytometry"
stopifnot(dir.exists(fcs_root), file.exists("README.md"))

# ---- FCS reading and gating (as in Supplementary Figure 22) ----
read_fcs <- function(path) {
  con <- file(path, "rb"); on.exit(close(con))
  hdr <- readChar(con, 58, useBytes = TRUE)
  ts <- as.integer(substr(hdr, 11, 18)); te <- as.integer(substr(hdr, 19, 26))
  seek(con, ts); txt <- readChar(con, te - ts + 1, useBytes = TRUE)
  d <- substr(txt, 1, 1); parts <- strsplit(substring(txt, 2), d, fixed = TRUE)[[1]]
  kw <- setNames(parts[seq(2, length(parts), 2)], toupper(parts[seq(1, length(parts), 2)]))
  stopifnot(kw[["$DATATYPE"]] == "F")
  npar <- as.integer(kw[["$PAR"]]); ntot <- as.integer(kw[["$TOT"]])
  endian <- if (kw[["$BYTEORD"]] == "1,2,3,4") "little" else "big"
  seek(con, as.numeric(trimws(kw[["$BEGINDATA"]])))
  m <- matrix(readBin(con, "numeric", n = npar * ntot, size = 4, endian = endian), ncol = npar, byrow = TRUE)
  colnames(m) <- vapply(seq_len(npar), function(i) kw[[paste0("$P", i, "N")]], "")
  m
}

fasinh <- function(x, t = 262144, m = 4.5) asinh(x * sinh(m * log(10)) / t) / (m * log(10))

parse_template <- function(csv) {
  gt <- read.csv(csv, stringsAsFactors = FALSE)
  setNames(lapply(seq_len(nrow(gt)), function(i) {
    nums <- as.numeric(strsplit(sub(".*boundaries = structure\\(c\\(([^)]*)\\).*", "\\1",
                                    gt$gating_args[i]), ",")[[1]])
    dims <- strsplit(gt$dims[i], ",")[[1]]
    list(parent = gt$parent[i], dims = dims, poly = matrix(nums, ncol = 2, dimnames = list(NULL, dims)))
  }), gt$alias)
}

apply_gates <- function(tm, gates) {
  keep <- list(root = rep(TRUE, nrow(tm)))
  for (g in names(gates)) {
    G <- gates[[g]]
    keep[[g]] <- keep[[G$parent]] &
      sp::point.in.polygon(tm[, G$dims[1]], tm[, G$dims[2]], G$poly[, 1], G$poly[, 2]) > 0
  }
  keep
}

# ---- Experiments ----
# Each entry: output folder, FCS folder, samples (fcs_file + metadata), gates, SYTO9 detector, and the
# check: either saved Live/Dead counts (check_live, check_dead) or published % of single cells
# (check_live_pct, check_dead_pct, two decimals as printed in the figure).
tmpl <- function(folder, f) parse_template(file.path(folder, "data", f))
experiments <- list()

# Supplementary Figure 15: heat-killing controls. Parent gates from v1, Live/Dead gates from v2 (as in
# the source notebook). Published Live_cells % from the figure scatter panels (folder README).
s15 <- read.csv("Supplementary_Figure_15/data/Vignette-Experiment-Details.csv")
s15 <- data.frame(figure = "Supplementary Figure 15", panel = LETTERS[1:6], fcs_file = s15$name,
                  growth = s15$growth, expected_viability = s15$viability,
                  check_live_pct = c(91.62, 54.30, 0.03, 95.53, 49.32, 9.53))
experiments$S15 <- list(
  folder = "Supplementary_Figure_15", samples = s15, syto9 = "B12-A",
  fcs_dir = "X FINISHED -- Candida_albicans_Fungicidal_Drug_Screening/Supplementary Figure Reanalysis/HeatKilling_FCS_Analysis/FCS_files",
  gates = c(tmpl("Supplementary_Figure_15", "cytek_gating_OzanImir_20250918_v1.csv")[c("Cells", "Single_cells")],
            tmpl("Supplementary_Figure_15", "cytek_gating_OzanImir_20250918_v2.csv")))

# Supplementary Figures 16, 17, 19, 20: Strain1 (SC5314) caspofungin / micafungin, panels A-F = untreated,
# 0.001-10 ug/mL. Published percentages checked for Supplementary Figure 16.
cm <- read.csv("Supplementary_Figures_16-21/data/Casp_Mica/Vignette-Experiment-Details.csv")
cm <- cm[cm$strain == "Strain1" & cm$drug %in% c("Caspofungin", "Micafungin"), ]
cm$figure <- paste("Supplementary Figure",
                   c(exponential.Caspofungin = 16, exponential.Micafungin = 17,
                     quiescent.Caspofungin = 19, quiescent.Micafungin = 20)[paste(cm$growth, cm$drug, sep = ".")])
cm <- cm[order(cm$figure, cm$dose), ]
cm$panel <- LETTERS[ave(seq_along(cm$dose), cm$figure, FUN = seq_along)]
cm <- data.frame(figure = cm$figure, panel = cm$panel, fcs_file = cm$name, strain = "SC5314 (Strain1)",
                 drug = cm$drug, dose_ug_per_mL = cm$dose, growth = cm$growth)
s16 <- cm$figure == "Supplementary Figure 16"
cm$check_live_pct[s16] <- c(97.23, 96.85, 97.05, 2.00, 1.76, 0.75)
cm$check_dead_pct[s16] <- c(1.18, 1.90, 1.25, 97.10, 97.24, 98.75)
experiments$S16_21_CaspMica <- list(
  folder = "Supplementary_Figures_16-21", samples = cm, syto9 = "B12-A",
  fcs_dir = "X FINISHED -- Candida_albicans_Fungicidal_Drug_Screening/Supplementary Figure Reanalysis/FCS_Analysis/FCS_files",
  gates = tmpl("Supplementary_Figures_16-21", "Casp_Mica/cytek_gating_OzanImir_20250911_v1.csv"))

# Supplementary Figures 18 and 21: amphotericin B, panels A-G = untreated, 0.001-20 ug/mL.
# Published percentages checked for Supplementary Figure 18.
ab <- read.csv("Supplementary_Figures_16-21/data/AmpB/161025-Experiment-Details.csv")$name
dose <- suppressWarnings(ifelse(grepl("Untreated", ab), 0, as.numeric(sub(".*-([0-9.]+)ug AmphotericinB\\.fcs$", "\\1", ab))))
growth <- ifelse(grepl("-Exponential-", ab), "exponential", "quiescent")
ab <- data.frame(figure = ifelse(growth == "exponential", "Supplementary Figure 18", "Supplementary Figure 21"),
                 fcs_file = ab, strain = "SC5314", drug = "Amphotericin B", dose_ug_per_mL = dose, growth = growth)
ab <- ab[order(ab$figure, ab$dose_ug_per_mL), ]
ab$panel <- LETTERS[ave(seq_along(ab$dose_ug_per_mL), ab$figure, FUN = seq_along)]
s18 <- ab$figure == "Supplementary Figure 18"
ab$check_live_pct[s18] <- c(97.19, 95.05, 95.97, 90.76, 96.58, 62.90, 31.94)
ab$check_dead_pct[s18] <- c(1.66, 1.26, 0.98, 0.99, 1.56, 22.06, 55.37)
experiments$S16_21_AmpB <- list(
  folder = "Supplementary_Figures_16-21", samples = ab, syto9 = "B12-A",
  fcs_dir = "X FINISHED -- AmpB_LabStrain_NewRange/FCS_files",
  gates = tmpl("Supplementary_Figures_16-21", "AmpB/cytek_gating_OzanImir_20251009_v2.csv"))

# Supplementary Figure 22 (= Figure 6A samples): two experiments with their own templates and SYTO9 detectors.
s22 <- read.csv("Supplementary_Figure_22/data/Figure_6A_samples.csv")
for (st in unique(s22$state)) {
  x <- s22[s22$state == st, ]
  experiments[[paste0("S22_", st)]] <- list(
    folder = "Supplementary_Figure_22", syto9 = unique(x$syto9_channel), fcs_dir = unique(x$fcs_subdir),
    gates = tmpl("Supplementary_Figure_22", unique(x$gating_template)),
    samples = data.frame(figure = "Supplementary Figure 22", panel = NA, fcs_file = x$fcs_file, state = x$state,
                         knockout = x$knockout, replicate = x$replicate,
                         check_live = x$Live_cells, check_dead = x$Dead_cells))
}

# Supplementary Figure 23 (= Figure 6 TF KO screen): checked against the per-strain table.
s23 <- read.csv("Supplementary_Figure_23/data/sample_sheet_vignette_simple.csv")
r23 <- read.csv("Supplementary_Figure_23/data/OzanImir_20260310_v1_viability_results.csv")
r23 <- r23[match(sub("\\.fcs$", "", s23$name), sub("\\.fcs$", "", r23$sample)), ]
stopifnot(!anyNA(r23$Live_cells))
experiments$S23 <- list(
  folder = "Supplementary_Figure_23", syto9 = "B7-A", fcs_dir = "Knockout_Quiescence_Viability_2/FCS_files",
  gates = tmpl("Supplementary_Figure_23", "cytek_gating_OzanImir_20260310_v1.csv"),
  samples = data.frame(figure = "Supplementary Figure 23", panel = NA, fcs_file = s23$name, strain = s23$strain,
                       check_live = r23$Live_cells, check_dead = r23$Dead_cells))

# Supplementary Figure 24 (= Figure 6 validation of selected KOs, Day 3 / Day 7).
s24 <- read.csv("Supplementary_Figure_24/data/sample_sheet_vignette_simple.csv")
r24 <- read.csv("Supplementary_Figure_24/data/viability_by_replicate_OzanImir_20260401_v1.csv")
r24 <- r24[match(sub("\\.fcs$", "", s24$name), sub("\\.fcs$", "", r24$name)), ]
stopifnot(!anyNA(r24$Live_cells))
experiments$S24 <- list(
  folder = "Supplementary_Figure_24", syto9 = "B3-A", fcs_dir = "Knockout_Quiescence_Viability_3_Validation/FCS_files",
  gates = tmpl("Supplementary_Figure_24", "cytek_gating_OzanImir_20260401_v1.csv"),
  samples = data.frame(figure = "Supplementary Figure 24", panel = NA, fcs_file = s24$name, well = s24$well,
                       day = s24$day, strain = s24$strain, knockout = s24$knockout,
                       check_live = r24$Live_cells, check_dead = r24$Dead_cells))

# ---- Export ----
pop_levels <- c("not_Cells", "Cells_not_single", "Single_ungated", "Live_cells", "Dead_cells", "Live_and_Dead")
counts_by_folder <- list()
for (id in names(experiments)) {
  E <- experiments[[id]]
  out_dir <- file.path(E$folder, "data", "events"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  dims <- unique(unlist(lapply(E$gates, `[[`, "dims")))
  stopifnot(all(c("YG4-A", E$syto9) %in% dims))
  rows <- vector("list", nrow(E$samples))
  for (i in seq_len(nrow(E$samples))) {
    f <- E$samples$fcs_file[i]
    raw <- read_fcs(file.path(fcs_root, E$fcs_dir, f)); tm <- raw
    for (ch in dims) tm[, ch] <- fasinh(raw[, ch])
    k <- apply_gates(tm, E$gates)
    pop <- ifelse(!k$Cells, "not_Cells", ifelse(!k$Single_cells, "Cells_not_single",
             ifelse(k$Live_cells & k$Dead_cells, "Live_and_Dead",
             ifelse(k$Live_cells, "Live_cells", ifelse(k$Dead_cells, "Dead_cells", "Single_ungated")))))
    fwrite(data.table(PI = round(raw[, "YG4-A"]), SYTO9 = round(raw[, E$syto9]), population = pop),
           file.path(out_dir, paste0(sub("\\.fcs$", "", f), ".csv.gz")), compress = "gzip")
    n <- table(factor(pop, pop_levels))
    sc <- sum(k$Single_cells)
    rows[[i]] <- data.frame(events_file = paste0("events/", sub("\\.fcs$", "", f), ".csv.gz"),
                            SYTO9_detector = E$syto9, all_events = nrow(raw), Cells = sum(k$Cells),
                            Single_cells = sc, Live_cells = sum(k$Live_cells), Dead_cells = sum(k$Dead_cells),
                            Live_and_Dead = n[["Live_and_Dead"]], Single_ungated = n[["Single_ungated"]],
                            Live_pct_of_single = 100 * sum(k$Live_cells) / sc,
                            Dead_pct_of_single = 100 * sum(k$Dead_cells) / sc,
                            viability_pct = 100 * sum(k$Live_cells) / (sum(k$Live_cells) + sum(k$Dead_cells)))
  }
  res <- cbind(E$samples, do.call(rbind, rows))
  # Checks against saved counts / published percentages
  if ("check_live" %in% names(res)) {
    dmax <- pmax(abs(res$Live_cells - res$check_live), abs(res$Dead_cells - res$check_dead))
    res$check <- ifelse(dmax == 0, "matches saved Live/Dead counts",
                 ifelse(dmax == 1, "differs from saved counts by 1 event (event on a gate edge)", "MISMATCH"))
  } else {
    if (is.null(res$check_dead_pct)) res$check_dead_pct <- NA_real_
    res$Live_pct_diff_vs_published <- round(res$Live_pct_of_single, 2) - res$check_live_pct
    res$Dead_pct_diff_vs_published <- round(res$Dead_pct_of_single, 2) - res$check_dead_pct
    maxdiff <- pmax(abs(res$Live_pct_diff_vs_published), abs(res$Dead_pct_diff_vs_published), na.rm = TRUE)
    res$check <- ifelse(is.na(res$check_live_pct), "not checked (no published value transcribed)",
                 ifelse(maxdiff < 0.005, "matches published % of single cells",
                        "differs from published % (see *_diff_vs_published)"))
  }
  cat(sprintf("%-22s %4d files  %s\n", id, nrow(res), paste(names(table(res$check)), table(res$check), collapse = "; ")))
  counts_by_folder[[E$folder]] <- rbind(counts_by_folder[[E$folder]], res, make.row.names = FALSE)
}

for (folder in names(counts_by_folder)) {
  res <- counts_by_folder[[folder]]
  fwrite(res, file.path(folder, "data", "events", "gate_counts.csv"))
}
bad <- unlist(lapply(counts_by_folder, function(r) r$fcs_file[r$check == "MISMATCH"]))
if (length(bad)) stop("Live/Dead counts differ from the saved counts for: ", paste(bad, collapse = ", "))
cat("No sample differs from the saved Live/Dead counts by more than one event.\n")
