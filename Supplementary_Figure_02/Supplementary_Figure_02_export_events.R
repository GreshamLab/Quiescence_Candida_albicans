# Supplementary Figure 2: export the DNA-content (SYTOX Green) flow data and the gate statistics
# behind the 36 histograms, so that the figure can be checked without the raw FCS files.
#
# Writes
#   data/SpectroFlo_SYTOX_Green_gate_statistics.csv   the SpectroFlo gate-statistic exports
#       (All Events, Cells, 2n, 4n, Cluster) for the 72 FCS files, with medium / time / replicate parsed
#   output/Supplementary_Figure_02_panel_values.csv  one row per figure panel: the FCS file(s) shown,
#       2n and 4n counts, 2n % and 4n % of (2n + 4n), the percentages printed in the figure and the difference
#   data/events/<FCS name>.csv.gz                    one row per recorded event: FSC-A, SSC-A, B2-A, B3-A
#       (raw instrument units, rounded to the nearest integer)
#
# Notes
# * The Cells, 2n, 4n and Cluster gates were drawn in SpectroFlo 3.3; their coordinates and the detector
#   used for the DNA histogram were not saved (not in the FCS keywords either). SYTOX Green is recorded
#   most strongly on B3-A and B2-A, which are both exported, together with FSC-A and SSC-A for the cell gate.
# * 2, 4 and 6 h panels each show one tube (50,000 events). 24, 48 and 72 h panels each show one biological
#   replicate with its three technical replicates pooled (3 x 100,000 events). Panels are assigned to files
#   by matching the printed percentages (best of the possible row orders within each medium x time).
#
# Run from this folder (R 4.6.1, package data.table):
#   Rscript Supplementary_Figure_02_export_events.R ["/path/to/MediaEffect3_DC+BF"]
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args)) args[1] else
  "/scratch/obi203/data/Cytek Flow Cytometry/X FINISHED -- Cell Cycle/MediaEffect3_DC+BF"
stopifnot(dir.exists(src))
dir.create("data/events", recursive = TRUE, showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)

# ---- SpectroFlo gate statistics ----
exports <- c("Ozan_CellCycle_MediaEffect3-DC+BF_Ozan_SYTOX_Green_CellCycle_Minimal.CSV",
             "Ozan_CellCycle_MediaEffect3-SecondHalf_Ozan_SYTOX_Green_CellCycle_Minimal.CSV",
             "Ozan_CellCycle_MediaEffect3-SecondHalf_Ozan_SYTOX_Green_CellCycle_Rich.CSV")
gs <- rbindlist(lapply(exports, function(f) {
  x <- fread(file.path(src, f), encoding = "UTF-8")
  setnames(x, 1, "sample"); x[, spectroflo_export := f]
}))
setnames(gs, gsub(" ", "_", gsub("%", "pct", names(gs))))
gs[, sample := sub("^﻿", "", sample)]
num <- setdiff(names(gs), c("sample", "spectroflo_export"))
gs[, (num) := lapply(.SD, as.numeric), .SDcols = num]
gs[, `:=`(fcs_file = paste0(sample, ".fcs"),
          medium = ifelse(grepl("Rich", sample), "Rich", "Minimal"),
          time_h = as.integer(sub(".*[-_]([0-9]+)hour.*", "\\1", sample)))]
gs[, bio_rep := ifelse(time_h <= 6, as.integer(sub(".*Tube_0*([0-9]+)$", "\\1", sample)),
                       as.integer(sub(".*hour-([0-9])-.*", "\\1", sample)))]
gs[, tech_rep := ifelse(time_h <= 6, NA_integer_, as.integer(sub(".*Rep([0-9])$", "\\1", sample)))]
stopifnot(nrow(gs) == 72, !anyNA(gs$time_h), !anyNA(gs$bio_rep), all(file.exists(file.path(src, gs$fcs_file))))
setcolorder(gs, c("fcs_file", "medium", "time_h", "bio_rep", "tech_rep"))
gs[, sample := NULL]
fwrite(gs[order(medium != "Rich", time_h, bio_rep, tech_rep)], "data/SpectroFlo_SYTOX_Green_gate_statistics.csv")

# ---- Panels ----
# Percentages printed in the figure (2n %, 4n %), rows 1-3 of each medium, columns 2-72 h.
printed <- fread(text = "
medium,time_h,row,fig_2n_pct,fig_4n_pct
Rich,2,1,44.8,55.2
Rich,2,2,41.0,59.0
Rich,2,3,47.9,52.1
Rich,4,1,43.1,56.9
Rich,4,2,49.6,50.4
Rich,4,3,44.3,55.7
Rich,6,1,47.1,52.9
Rich,6,2,51.0,49.0
Rich,6,3,49.6,50.4
Rich,24,1,47.8,52.2
Rich,24,2,51.8,41.3
Rich,24,3,53.9,46.1
Rich,48,1,60.7,39.3
Rich,48,2,56.4,43.6
Rich,48,3,62.0,38.0
Rich,72,1,61.7,38.3
Rich,72,2,54.0,46.0
Rich,72,3,62.3,37.8
Minimal,2,1,40.5,59.5
Minimal,2,2,44.0,56.0
Minimal,2,3,44.8,55.2
Minimal,4,1,44.5,55.5
Minimal,4,2,40.0,60.0
Minimal,4,3,39.3,60.7
Minimal,6,1,35.0,65.0
Minimal,6,2,35.8,64.2
Minimal,6,3,35.2,64.8
Minimal,24,1,41.0,59.0
Minimal,24,2,49.9,50.1
Minimal,24,3,42.8,57.2
Minimal,48,1,54.8,45.2
Minimal,48,2,41.5,58.5
Minimal,48,3,50.0,50.0
Minimal,72,1,62.9,37.1
Minimal,72,2,57.7,42.3
Minimal,72,3,57.4,42.6")

units <- gs[, .(fcs_files = paste(fcs_file, collapse = "; "), n_files = .N, all_events = sum(All_Events_Count),
                Cells = sum(Cells_Count), n_2n = sum(`2n_Count`), n_4n = sum(`4n_Count`), Cluster = sum(Cluster_Count)),
            by = .(medium, time_h, bio_rep)]
units[, `:=`(pct_2n = 100 * n_2n / (n_2n + n_4n), pct_4n = 100 * n_4n / (n_2n + n_4n))]

perms <- list(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
panels <- rbindlist(lapply(split(printed, by = c("medium", "time_h")), function(p) {
  u <- units[medium == p$medium[1] & time_h == p$time_h[1]][order(bio_rep)]
  cost <- sapply(perms, function(o) sum(abs(u$pct_2n[o] - p$fig_2n_pct)))
  cbind(p, u[perms[[which.min(cost)]], !c("medium", "time_h")])
}))
panels[, `:=`(diff_2n = round(pct_2n, 2) - fig_2n_pct, diff_4n = round(pct_4n, 2) - fig_4n_pct)]
panels[, note := fifelse(abs(diff_2n) <= 0.1 + 1e-9 & abs(diff_4n) <= 0.1 + 1e-9, "matches printed % (to 0.1)",
                 fifelse(abs(diff_2n) <= 0.1 + 1e-9, "2n matches; printed 4n % does not (2n + 4n != 100 in the figure)",
                         "differs from printed %"))]
setcolorder(panels, c("medium", "time_h", "row", "bio_rep", "fcs_files"))
fwrite(panels[order(medium != "Rich", row, time_h)], "output/Supplementary_Figure_02_panel_values.csv")
print(panels[, .(medium, time_h, row, bio_rep, pct_2n = round(pct_2n, 2), fig_2n_pct, pct_4n = round(pct_4n, 2), fig_4n_pct, note)])

# ---- Events ----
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
channels <- c("FSC-A", "SSC-A", "B2-A", "B3-A")
for (f in gs$fcs_file) {
  m <- read_fcs(file.path(src, f))
  stopifnot(nrow(m) == gs[fcs_file == f, All_Events_Count])
  fwrite(as.data.table(round(m[, channels])), file.path("data/events", sub("\\.fcs$", ".csv.gz", f)), compress = "gzip")
}
cat("Wrote", nrow(gs), "event files\n")
