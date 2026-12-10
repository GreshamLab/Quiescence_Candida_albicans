# Per-event flow cytometry data

The raw FCS files are not distributed. In their place, each flow cytometry figure folder has a
`data/events/` folder with one gzipped CSV per FCS file, holding the channels that the figure shows for
every recorded event, plus a table of per-sample gate counts. All values are raw instrument units
(Cytek Aurora, SpectroFlo 3.3), rounded to the nearest integer.

| Figure | Folder | FCS files | Columns | Gate counts |
|---|---|---|---|---|
| Supplementary Figure 2 (DNA content) | `Supplementary_Figure_02/data/events/` | 72 | `FSC-A`, `SSC-A`, `B2-A`, `B3-A` | `data/SpectroFlo_SYTOX_Green_gate_statistics.csv`, `output/Supplementary_Figure_02_panel_values.csv` |
| Supplementary Figure 15 (heat-killing controls) | `Supplementary_Figure_15/data/events/` | 6 | `PI`, `SYTO9`, `population` | `data/events/gate_counts.csv` |
| Supplementary Figures 16–21 (antifungal-treated SC5314) | `Supplementary_Figures_16-21/data/events/` | 38 | `PI`, `SYTO9`, `population` | `data/events/gate_counts.csv` |
| Supplementary Figure 22 (= Figure 6A samples) | `Supplementary_Figure_22/data/events/` | 24 | `PI`, `SYTO9`, `population` | `data/events/gate_counts.csv` |
| Supplementary Figure 23 (= Figure 6 TF KO screen) | `Supplementary_Figure_23/data/events/` | 167 | `PI`, `SYTO9`, `population` | `data/events/gate_counts.csv` |
| Supplementary Figure 24 (= Figure 6 TF KO validation) | `Supplementary_Figure_24/data/events/` | 120 | `PI`, `SYTO9`, `population` | `data/events/gate_counts.csv` |

## PI/SYTO9 figures (Supplementary Figures 15–24)

`export_PI_SYTO9_events.R` writes these files.

- `PI` is detector YG4-A.
- `SYTO9` is the detector used in that experiment's gates: B12-A (Supplementary Figures 15–21), B7-A
  (Supplementary Figure 23 and the exponential samples of Supplementary Figure 22) or B3-A
  (Supplementary Figure 24 and the quiescent samples of Supplementary Figure 22). `gate_counts.csv` gives
  the detector for each file.
- `population` is the gate each event ends up in:

  | Value | Meaning |
  |---|---|
  | `not_Cells` | Outside the Cells gate (FSC-A/SSC-A) |
  | `Cells_not_single` | In Cells, outside Single_cells (SSC-A/SSC-H) |
  | `Single_ungated` | Single cell in neither the Live_cells nor the Dead_cells gate |
  | `Live_cells` | Single cell in the Live_cells gate (PI/SYTO9) |
  | `Dead_cells` | Single cell in the Dead_cells gate (PI/SYTO9) |
  | `Live_and_Dead` | Single cell inside both polygons where they overlap. CytoExploreR counts these in both gates. Mainly found with the amphotericin B template. |

The gates come from each folder's saved CytoExploreR gatingTemplates (`data/cytek_gating_*.csv`). They
are applied after the flowJo arcsinh transform that CytoExploreR used (T = 262144, M = 4.5, A = 0). The
gates were applied to the unrounded values, so `population` is exact even though the exported values
are rounded. To redraw the published plots:

- Use every event for histograms drawn from all recorded events (Supplementary Figures 15–21).
- Use `population` in `Single_ungated`, `Live_cells`, `Dead_cells` and `Live_and_Dead` for single-cell plots.
- Apply `asinh(x * sinh(4.5 * log(10)) / 262144) / (4.5 * log(10))` to `PI` and `SYTO9` to put them
  on the gate axes.

`gate_counts.csv` has one row per FCS file: sample metadata, event counts per gate, Live and Dead %
of single cells, and viability = Live / (Live + Dead). Its `check` column records how the
recomputed counts compare with the saved or published values:

| Figure | Compared with | Result |
|---|---|---|
| Supplementary Figure 22 | Saved Live/Dead counts behind Figure 6A | 24 of 24 identical |
| Supplementary Figure 23 | `OzanImir_20260310_v1_viability_results.csv` | 167 of 167 identical |
| Supplementary Figure 24 | `viability_by_replicate_OzanImir_20260401_v1.csv` | 119 of 120 identical. Day 7 C5 Well_014 (*tye7*Δ) has 32,844 Live cells vs 32,845 saved, probably an event on a gate edge. Viability agrees to 5 decimals. |
| Supplementary Figure 16 | Percentages printed in the figure | D–F identical. A–C within 0.14 percentage points. |
| Supplementary Figure 18 | Percentages printed in the figure | All panels within 0.22 percentage points |
| Supplementary Figure 15 | Percentages printed in the figure | Not reproduced: the saved templates are not the published gates (see `Supplementary_Figure_15/README.md`) |
| Supplementary Figures 17, 19, 20, 21 | – | Not compared (printed values not transcribed) |

To regenerate, run from the repository root with the FCS folder as argument. It takes about 2 minutes
with R 4.6.1 and needs the packages data.table and sp. `--no-init-file` skips the renv autoloader in
`.Rprofile`.

```sh
Rscript --no-init-file flow_cytometry_export/export_PI_SYTO9_events.R "/path/to/Cytek Flow Cytometry"
```

The script stops if any Supplementary Figure 22–24 sample differs from its saved counts by more than one event.

## Supplementary Figure 2

See `Supplementary_Figure_02/README.md`. The 2n/4n gates were drawn in SpectroFlo and their coordinates
were not saved, so the event files carry no gate column. The gate counts come from the SpectroFlo exports.
