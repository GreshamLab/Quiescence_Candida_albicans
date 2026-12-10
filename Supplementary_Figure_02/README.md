# Supplementary Figure 2. DNA content analysis of proliferative and quiescent cultures in rich and minimal media

**Status:** Image (histograms exported from SpectroFlo). Per-event data and the gate statistics behind every panel are in this folder; raw FCS not distributed.

![Supplementary Figure 2](Supplementary_Figure_02.png)

## Legend

**Supplementary Figure 2.** DNA content analysis of proliferative and quiescent cultures in rich and minimal media. Distribution of 2n and 4n DNA peaks. N = 50,000 events for each panel.

## Panels

| Panel | Content | Code | Input data | Status |
|---|---|---|---|---|
| – | SYTOX Green DNA-content histograms (2n/4n) | `Supplementary_Figure_02_export_events.R` (exports the data; the histograms were drawn in SpectroFlo) | `data/events/`, `data/SpectroFlo_SYTOX_Green_gate_statistics.csv` | Gate statistics reproduce the printed percentages (see Notes) |

## Notes

Histograms were exported from Cytek SpectroFlo. The gated 2n percentages used in Figure 1 are in `Figure_1/`.

### Per-event data and gate statistics

| File | Content |
|---|---|
| `data/events/<FCS name>.csv.gz` (72 files) | `FSC-A`, `SSC-A`, `B2-A`, `B3-A` for every recorded event, in raw instrument units rounded to integers. SYTOX Green is recorded most strongly on B3-A and B2-A. The detector used for the SpectroFlo histograms was not saved, so both are included. |
| `data/SpectroFlo_SYTOX_Green_gate_statistics.csv` | SpectroFlo gate statistics (All Events, Cells, 2n, 4n, Cluster) per FCS file, with medium, time and replicate. The gates were drawn in SpectroFlo and their coordinates were not saved. |
| `output/Supplementary_Figure_02_panel_values.csv` | One row per panel: the FCS file(s) shown, 2n and 4n counts, 2n % and 4n % of (2n + 4n), the printed percentages and the difference |

All three are written by `Supplementary_Figure_02_export_events.R`. Run it from this folder with the
FCS folder (`Cytek Flow Cytometry/X FINISHED -- Cell Cycle/MediaEffect3_DC+BF`) as argument, using R
4.6.1 and data.table.

### Panel contents
- **2, 4 and 6 h panels:** each shows one tube of 50,000 events. Source: the `MediaEffect3-DC+BF-*-Tube_00n` files.
- **24, 48 and 72 h panels:** each shows one biological replicate, with its three technical replicates
  (`Rep1`–`Rep3`) pooled, 300,000 events. The legend's "N = 50,000 events for each panel" is correct
  for 2–6 h only.
- **Assignment:** panels are matched to files by their printed percentages. Within a time point the
  row order does not always follow the replicate number. `bio_rep` in the panel table gives it.
- **Agreement:** 34 of 36 panels match the printed percentages to 0.1 (SpectroFlo truncates rather
  than rounds). Two do not:
  - **Rich 24 h, row 2:** the printed 4n value, 41.3 %, should be 48.2 %. The 2n value (51.8 %) is correct.
  - **Rich 72 h, row 3:** printed 62.3 % / 37.8 %. The gate counts give 62.45 % / 37.55 %.
