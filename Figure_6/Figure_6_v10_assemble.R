# Figure 6 (v10). Transcriptional regulation of quiescence.
#   v10: same as v9 except the KO vs WT block of F: only the 72 h log2FC of each KO vs WT is shown (one row per
#        KO: nrg1, stp4, ndt80); the 6 h rows are removed. The block titles on the left of F
#        ("WT rich, vs 2 h", "KO vs WT, 72 h", "CGD") are replaced by "Timecourse" and "Δ / WT at 72 h"; the CGD
#        block has no title.
#   v9: same panels and data as v8, two display changes:
#      - the "DE genes annotated to:" key (volcano categories of B-D) is removed from the figure so that row 2
#        is panel E alone; the category colours and shapes are described in the legend text.
#      - F: the KO vs WT rows (log2FC, scale +/-1.5) use a purple-green diverging ramp (ColorBrewer PRGn),
#        separate from the red-blue ramp of the WT rich-medium time course (log2FC vs 2 h, scale +/-4), so that
#        the two log2FC scales cannot be confused.
#   v8: one-page portrait layout, drawn at final print size (7.5 x 10 in = US Letter with 0.5 in margins), with
#      text sizes set for print (6-7 pt; gene labels 4.5-5.5 pt). Same panels and data as v7:
#      row 1 = A-D, row 2 = E + the volcano key, row 3 = F, turned sideways (genes as columns, same left-to-right
#      order as v7's top-to-bottom order) so that it spans the page width.
#      In B-D the y axis is shared, so only B carries the y title.
#   v7 layout: A-D as in v6 (Day 3 viability ratio; nrg1, stp4, ndt80 x time volcanoes, now on shared x and y axes). E and F are panels B and C of meta_analysis/output/Meta_analysis_summary_figure, redrawn here in
#      ggplot from the tables that meta_analysis/make_figure.py writes (copied to data/meta_analysis/):
#      E) drug-sensitivity genes per Figure 4 time-course cluster; bubble area ~ 8 + 3.2 x overlap, fill =
#         log2((observed + 0.5) / (expected + 0.5)), black outline = BH-adjusted Fisher p < 0.05.
#      F) cluster 8 drug-tolerance program (51 genes): WT rich-medium log2FC vs 2 h; log2FC of each KO vs the
#         background strain (shown as WT) at 6 h and 72 h, dot = padj < 0.05, x = KO'd gene itself;
#         CGD columns = decreased-resistance annotation for caspofungin / micafungin / amphotericin B.
#      The on-figure caption of v6 is removed; its text is in the README legend.
#   v6 notes below.
#   A) Day 3 quiescent / exponential viability of WT (SC5314) and the three TF KOs profiled by RNA-seq
#      (NRG1, NDT80, STP4). Quiescent = Day 3 samples of the 19-KO validation (OzanImir_20260401_v1, the
#      same data as the supplementary panel). Exponential = untreated rich-media samples of the resubmission
#      experiment OzanImir_20260809_v1 (6HC group; NRG1: DR-group untreated, its 6HC untreated samples were
#      removed; same rule as Figure_6_TFKO_micafungin_proliferative.Rmd). The two are separate experiments.
#      Each quiescent replicate is divided by the mean exponential viability of the same strain.
#      Bars = mean ratio, error bars = SE, points = replicates (n = 3); dashed line = WT mean.
#      Stars: Student t-test (pooled variance) of KO vs WT ratios, BH-adjusted over the three KOs.
#   B-D) Strain x time interaction volcanoes, (KO 72h - KO 6h) - (BG 72h - BG 6h), for NRG, STP, NDT
#        (same contrasts as CandidaTFKO5/analysis/results_quiescence/volcanoes/volcano_*_x_time_vs_BG_.png).
#        DE = padj < 0.05 and |shrunken LFC| >= 1 (DESeq2 + ashr). DE genes annotated in CGD GO (root term
#        + all descendants) are coloured: autophagy-related (GO:0006914 autophagy, GO:0000423 mitophagy,
#        GO:0000045 autophagosome assembly), biofilm formation (GO:0042710), drug resistance (GO:0009410
#        response to xenobiotic stimulus [CGD's former "response to drug"], GO:2001038, GO:0015903,
#        GO:0045117). The top 10 upregulated genes per KO are labelled in bold dark red, ranked by
#        -log10(padj) x log2FC among DE up genes, selection markers excluded (the same ranking as the
#        source volcanoes, which name the top 20).
#        v5: cytosolic ribosomal protein genes are removed from B-D before plotting and before the top-10
#        ranking (CGD GO cellular component GO:0022625 cytosolic large / GO:0022627 cytosolic small ribosomal
#        subunit, plus RPL/RPS/RPP gene names). The DE-gene counts in each panel exclude them too.
#   v6: panel titles removed; larger axis titles, axis text and legend; B-D x axis labelled with the contrast
#       formula instead of "Interaction log2 fold change".
#   Reviewer revision (displayed text only; sample IDs in the data are unchanged): KOs shown in delta notation
#       (nrg1Δ, ndt80Δ, stp4Δ; WT stays WT); the background strain "BG" is shown as WT; log axis labels and the
#       caption use true subscripts (log₂, −log₁₀). Rendered with ggtext markdown (plotmath italic spaced letters badly).
#   Supplement: Day 3 / Day 7 quiescent viability of the 19 validated TF KOs vs WT on the same day
#        (OzanImir_20260401_v1; Welch t-test vs WT, BH within day, as in Figure_6_TFKO_viability_validation.Rmd).
# Run from this folder: Rscript Figure_6_v10_assemble.R   (R 4.6.1; GO.db, dplyr, tidyr, ggplot2, ggrepel, patchwork, ggtext)
invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))  # labels contain Unicode (Δ, −, ×)
suppressPackageStartupMessages({
  library(GO.db); library(AnnotationDbi)
  library(dplyr); library(ggplot2); library(ggrepel); library(patchwork); library(ggtext)
})
val_csv <- "data/flow_validation/viability_by_replicate_OzanImir_20260401_v1.csv"
exp_csv <- "data/flow_micafungin_proliferative/viability_normalized_to_untreated_OzanImir_20260809_v1.csv"
ix_csv <- "data/rnaseq_interaction/Q3_interaction_KO_vs_BG_all_genes.csv"
gaf_file <- "data/cgd_C_albicans_SC5314.gaf.gz"
out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE)

ink <- "#2b2b2a"; ink2 <- "#6b6a65"; top_col <- "#a11d1d"
theme_fig <- theme_classic(base_size = 8) +
  theme(axis.text = element_text(size = 10, colour = ink2), axis.title = element_text(size = 12, colour = ink),
        axis.line = element_line(colour = "grey55", linewidth = 0.3),
        axis.ticks = element_line(colour = "grey55", linewidth = 0.3),
        plot.title = element_text(size = 8.5, face = "bold", colour = ink),
        plot.subtitle = element_text(size = 7, colour = ink2),
        plot.tag = element_text(size = 14, face = "bold"))
star_of <- function(p) case_when(is.na(p) ~ "", p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "")

## ---- A: Day 3 quiescent / exponential viability (untreated) ----
a_strains <- c("WT", "NRG1", "NDT80", "STP4")
exp_v <- read.csv(exp_csv) %>% filter(dose == "Untreated", media == "Rich", knockout %in% a_strains) %>%
  mutate(viability = Live_cells / (Live_cells + Dead_cells))
stopifnot(all(exp_v$group[exp_v$knockout != "NRG1"] == "6HC"), all(table(exp_v$knockout) == 3))
qui_v <- read.csv(val_csv) %>% filter(day == "Day3", knockout %in% a_strains) %>%
  mutate(viability = Live_cells / (Live_cells + Dead_cells))
stopifnot(all(table(qui_v$knockout) == 3))
qe <- qui_v %>% select(knockout, well, qui = viability) %>%
  left_join(exp_v %>% group_by(knockout) %>% summarise(exp_mean = mean(viability)), by = "knockout") %>%
  mutate(ratio = qui / exp_mean, knockout = factor(knockout, a_strains))
qe_sum <- qe %>% group_by(knockout) %>%
  summarise(qui_mean = mean(qui), exp_mean = exp_mean[1], mean_ratio = mean(ratio),
            se = sd(ratio) / sqrt(n()), max_pt = max(ratio),
            p_value = if (knockout[1] == "WT") NA_real_ else t.test(ratio, qe$ratio[qe$knockout == "WT"], var.equal = TRUE)$p.value,
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p_value, "BH"), star = star_of(p_adj), grp = ifelse(knockout == "WT", "WT", "KO"))
print(qe_sum)
wt_ratio <- qe_sum$mean_ratio[qe_sum$knockout == "WT"]
pA <- ggplot(qe_sum, aes(knockout, mean_ratio)) +
  geom_col(aes(fill = grp), width = 0.68) +
  geom_hline(yintercept = wt_ratio, linetype = "dashed", linewidth = 0.35, colour = "#c0392b") +
  geom_errorbar(aes(ymin = mean_ratio - se, ymax = mean_ratio + se), width = 0.25, linewidth = 0.3, colour = ink) +
  geom_point(data = qe, aes(y = ratio), size = 1, colour = ink, alpha = 0.8,
             position = position_jitter(width = 0.1, height = 0, seed = 1)) +
  # stars sit above the bar; if that lands on the WT line, move them just above it
  geom_text(aes(y = ifelse(abs(pmax(max_pt, mean_ratio + se) + 0.02 - wt_ratio) < 0.035, wt_ratio + 0.012,
                           pmax(max_pt, mean_ratio + se) + 0.02), label = star),
            size = 3.4, colour = ink, vjust = 0) +
  scale_fill_manual(values = c(KO = "#5b87b8", WT = "#c0392b"), guide = "none") +
  scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.2), expand = c(0, 0)) +
  scale_x_discrete(labels = c(WT = "**WT**", NRG1 = "*nrg1*\u0394", NDT80 = "*ndt80*\u0394", STP4 = "*stp4*\u0394")) +
  labs(x = NULL, y = "Viability ratio, quiescent (Day 3) / exponential") +
  theme_fig +
  theme(axis.text.x = element_markdown(colour = ink, size = 11))

## ---- Supplement: 19 validated TF KOs, Day 3 / Day 7 quiescent viability vs WT (same day) ----
val <- read.csv(val_csv) %>%
  mutate(knockout = ifelse(knockout == "unspecified", "orf19.3253", knockout),
         viability = Live_cells / (Live_cells + Dead_cells),
         day = sub("Day", "Day ", day))
stopifnot(nrow(val) == 120L)
val_order <- unique(val$knockout[order(as.integer(sub("Well", "", val$well)))])  # plate layout, WT first
val_sum <- val %>% group_by(day, knockout) %>%
  summarise(mean_v = mean(viability), se = sd(viability) / sqrt(n()), max_pt = max(viability),
            p_value = if (knockout[1] == "WT") NA_real_ else
              t.test(viability, val$viability[val$knockout == "WT" & val$day == day[1]])$p.value,
            .groups = "drop") %>%
  group_by(day) %>% mutate(p_adj = p.adjust(p_value, "BH")) %>% ungroup() %>%
  mutate(star = star_of(p_adj), grp = ifelse(knockout == "WT", "WT", "KO"),
         knockout = factor(knockout, val_order))
pS <- ggplot(val_sum, aes(knockout, mean_v * 100)) +
  geom_col(aes(fill = grp), width = 0.72) +
  geom_errorbar(aes(ymin = (mean_v - se) * 100, ymax = pmin(mean_v + se, 1) * 100), width = 0.3,
                linewidth = 0.3, colour = ink) +
  geom_point(data = val %>% mutate(knockout = factor(knockout, val_order)), aes(y = viability * 100),
             size = 0.7, colour = ink, alpha = 0.75, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  geom_text(aes(y = pmax(max_pt, mean_v + se) * 100 + 1.5, label = star), size = 3.4, colour = ink, vjust = 0) +
  facet_wrap(~day, nrow = 1) +
  scale_fill_manual(values = c(KO = "#5b87b8", WT = "#c0392b"), guide = "none") +
  scale_y_continuous(limits = c(0, 108), breaks = seq(0, 100, 20), expand = c(0, 0)) +
  labs(x = NULL, y = "Viability (%)", title = "Quiescent viability of 19 selected TF KOs",
       caption = "Bars = mean of 3 replicates, error bars = SE. * BH-adjusted p < 0.05, Welch t-test vs WT on the same day.") +
  theme_fig +
  theme(axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1, colour = ink,
                                   face = ifelse(val_order == "WT", "bold", "italic")),
        strip.background = element_blank(), strip.text = element_text(size = 9, face = "bold", colour = ink),
        plot.caption = element_text(size = 7, colour = ink2))
ggsave(file.path(out_dir, "Supplementary_TFKO_validation_Day3_Day7.png"), pS, width = 11, height = 4, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Supplementary_TFKO_validation_Day3_Day7.pdf"), pS, width = 11, height = 4, bg = "white")
write.csv(val_sum %>% select(day, knockout, mean_v, se, p_value, p_adj, star),
          file.path(out_dir, "Supplementary_TFKO_validation_Day3_Day7_stats.csv"), row.names = FALSE)

## ---- gene categories from CGD GO (each root term + all descendants) ----
gaf <- read.delim(gzfile(gaf_file), comment.char = "!", header = FALSE, quote = "")
gaf <- gaf[!grepl("NOT", gaf$V4), ]
gaf$gene_id <- vapply(strsplit(gaf$V11, "\\|"), function(x) {
  y <- x[grepl("^C[1-7R]_\\d{5}[WC]$", x)]; if (length(y)) y[1] else NA_character_ }, "")
ribo_go <- unique(na.omit(gaf$gene_id[gaf$V9 == "C" & gaf$V5 %in% c("GO:0022625", "GO:0022627")]))
gaf <- gaf[gaf$V9 == "P", ]
off <- as.list(GOBPOFFSPRING)
go_genes <- function(roots) unique(na.omit(gaf$gene_id[gaf$V5 %in% unique(c(roots, unlist(off[roots])))]))
sets <- list(
  Mitophagy = go_genes("GO:0000423"),
  `Autophagosome assembly` = go_genes("GO:0000045"),
  Autophagy = go_genes("GO:0006914"),
  `Biofilm formation` = go_genes("GO:0042710"),
  # CGD maps "(cellular) response to drug" to response to xenobiotic stimulus; mostly mutant phenotypes
  `Drug resistance` = go_genes(c("GO:0009410", "GO:2001038", "GO:0015903", "GO:0045117")))
print(sapply(sets, length))

ix <- read.csv(ix_csv)
for (s in names(sets)) ix[[s]] <- ix$gene_id %in% sets[[s]]
ix$ribosomal <- ix$gene_id %in% ribo_go | grepl("^RP[LSP][0-9]", ix$gene)
print(ix %>% filter(sig) %>% group_by(contrast) %>% summarise(ribosomal_DE_removed = sum(ribosomal),
      ribosomal_DE_genes = paste(gene[ribosomal], collapse = " ")), width = Inf)
write.csv(ix %>% filter(ribosomal) %>% select(contrast, gene_id, gene, log2FC, padj, direction, note),
          file.path(out_dir, "Figure_6_v10_removed_ribosomal_genes.csv"), row.names = FALSE)
ix <- ix %>% filter(!is.na(padj), !ribosomal) %>%
  mutate(auto = Mitophagy | `Autophagosome assembly` | Autophagy,
         cats = paste0(ifelse(auto, "A", ""), ifelse(`Biofilm formation`, "B", ""), ifelse(`Drug resistance`, "D", "")),
         category = case_when(!sig | cats == "" ~ NA_character_,
                              auto ~ "Autophagy-related",
                              `Biofilm formation` & `Drug resistance` ~ "Biofilm + drug resistance",
                              `Biofilm formation` ~ "Biofilm formation",
                              TRUE ~ "Drug resistance"),
         mlp = -log10(padj)) %>%
  group_by(contrast) %>%
  mutate(up_score = ifelse(direction == "up" & !selection_marker, mlp * log2FC, NA_real_),
         top_up_rank = ifelse(is.na(up_score), NA_integer_, rank(-up_score, ties.method = "first", na.last = "keep")),
         top10 = !is.na(top_up_rank) & top_up_rank <= 10) %>%
  ungroup()


## =====================  v8: one-page portrait figure at print size  =====================
fs <- function(pt) pt / .pt                       # font size in pt -> ggplot text size
theme_page <- theme_classic(base_size = 6.5) +
  theme(axis.text = element_text(size = 6, colour = ink2), axis.title = element_text(size = 7, colour = ink),
        axis.line = element_line(colour = "grey55", linewidth = 0.25),
        axis.ticks = element_line(colour = "grey55", linewidth = 0.25),
        axis.ticks.length = unit(2, "pt"),
        legend.title = element_text(size = 7, colour = ink), legend.text = element_text(size = 6.5, colour = ink),
        legend.key.size = unit(9, "pt"),
        plot.tag = element_text(size = 11, face = "bold", colour = "black"),
        plot.margin = margin(4, 4, 4, 4))

## ---- A (redrawn at print size; same values as above) ----
pA <- ggplot(qe_sum, aes(knockout, mean_ratio)) +
  geom_col(aes(fill = grp), width = 0.68) +
  geom_hline(yintercept = wt_ratio, linetype = "dashed", linewidth = 0.3, colour = "#c0392b") +
  geom_errorbar(aes(ymin = mean_ratio - se, ymax = mean_ratio + se), width = 0.25, linewidth = 0.25, colour = ink) +
  geom_point(data = qe, aes(y = ratio), size = 0.5, colour = ink, alpha = 0.8,
             position = position_jitter(width = 0.1, height = 0, seed = 1)) +
  geom_text(aes(y = ifelse(abs(pmax(max_pt, mean_ratio + se) + 0.02 - wt_ratio) < 0.035, wt_ratio + 0.012,
                           pmax(max_pt, mean_ratio + se) + 0.02), label = star),
            size = fs(8), colour = ink, vjust = 0) +
  scale_fill_manual(values = c(KO = "#5b87b8", WT = "#c0392b"), guide = "none") +
  scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.2), expand = c(0, 0)) +
  scale_x_discrete(labels = c(WT = "**WT**", NRG1 = "*nrg1*Δ", NDT80 = "*ndt80*Δ", STP4 = "*stp4*Δ")) +
  labs(x = NULL, y = "Viability ratio,\nquiescent (Day 3) / exponential", tag = "A") +
  theme_page +
  theme(axis.text.x = element_markdown(colour = ink, size = 5.5))

## ---- B-D: strain x time interaction volcanoes (shared x and y axes) ----
cat_levels <- c("Autophagy-related", "Biofilm formation", "Drug resistance", "Biofilm + drug resistance",
                "Top 10 upregulated")
cat_cols <- setNames(c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", top_col), cat_levels)
cat_shapes <- setNames(c(23, 21, 24, 22, 21), cat_levels)
xlim_all <- max(abs(ix$log2FC)) * 1.05
ylim_all <- max(ix$mlp)
ko_gene <- c(NRG = "nrg1", STP = "stp4", NDT = "ndt80")  # displayed KO names (delta notation); BG shown as WT
volcano <- function(ko, y_title = TRUE) {
  g <- ko_gene[[ko]]
  d <- ix %>% filter(contrast == paste0(ko, " x time (vs BG)")) %>%
    mutate(bg = ifelse(sig, "DE", "ns"),
           category = ifelse(is.na(category) & top10, "Top 10 upregulated", category),
           category = factor(category, cat_levels))
  hl <- d %>% filter(!is.na(category)) %>% arrange(top10, desc(category))
  n_up <- sum(d$direction == "up"); n_dn <- sum(d$direction == "down")
  ggplot(d, aes(log2FC, mlp)) +
    geom_point(data = filter(d, bg == "ns"), colour = "grey85", size = 0.25, stroke = 0) +
    geom_point(data = filter(d, bg == "DE", is.na(category)), colour = "grey60", size = 0.3, stroke = 0) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", linewidth = 0.2, colour = "grey45") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.2, colour = "grey45") +
    geom_point(data = hl, aes(fill = category, shape = category), size = 1.25, stroke = 0.2, colour = "white") +
    geom_point(data = filter(hl, top10, category != cat_levels[5]), shape = 21, size = 1.9, stroke = 0.35,
               colour = top_col, fill = NA) +
    geom_text_repel(data = hl, aes(label = gene, colour = top10, fontface = ifelse(top10, "bold", "plain")),
                    size = fs(4.5), max.overlaps = Inf,
                    min.segment.length = 0, segment.size = 0.12, segment.colour = "grey55",
                    box.padding = 0.08, point.padding = 0.05, force = 2, max.time = 3, max.iter = 1e5, seed = 1) +
    scale_colour_manual(values = c(`FALSE` = ink, `TRUE` = top_col), guide = "none") +
    annotate("richtext", x = c(-xlim_all, xlim_all), y = Inf, vjust = 1, hjust = c(0, 1), size = fs(5),
             colour = ink2, fill = NA, label.colour = NA, lineheight = 1.05, label.padding = unit(0, "pt"),
             label = c(sprintf("weaker in<br>*%s*Δ (%d)", g, n_dn),
                       sprintf("stronger in<br>*%s*Δ (%d)", g, n_up))) +
    scale_fill_manual(values = cat_cols, drop = FALSE, name = "DE genes annotated to:") +
    scale_shape_manual(values = cat_shapes, drop = FALSE, name = "DE genes annotated to:") +
    guides(shape = "none", fill = guide_legend(override.aes = list(shape = unname(cat_shapes), size = 2.4))) +
    scale_x_continuous(limits = c(-xlim_all, xlim_all), breaks = seq(-6, 6, 3)) +
    scale_y_continuous(limits = c(0, ylim_all), expand = expansion(mult = c(0.02, 0.14))) +
    labs(x = sprintf("log<sub>2</sub> [(*%s*Δ 72h / *%s*Δ 6h) /<br>(WT 72h / WT 6h)]", g, g),
         y = if (y_title) "−log<sub>10</sub> adjusted p" else NULL) +
    theme_page + theme(axis.title.x = element_markdown(size = 6.5, colour = ink, lineheight = 1.1),
                       axis.title.y = element_markdown(size = 7, colour = ink))
}
pB <- volcano("NRG") + labs(tag = "B") + guides(fill = "none")  # v9: category key removed (in legend text)
pC <- volcano("STP", y_title = FALSE) + labs(tag = "C") + guides(fill = "none")
pD <- volcano("NDT", y_title = FALSE) + labs(tag = "D") + guides(fill = "none")

## ---- E: drug-sensitivity genes per time-course cluster (meta-analysis panel B) ----
diverge <- c("#2166AC", "#92C5DE", "#EDEDED", "#F4A582", "#B2182B")  # same ramp as the meta-analysis figure
enr_sets <- c("Any (high-confidence)", "Caspofungin", "Micafungin", "Amphotericin B")
enr <- read.csv("data/meta_analysis/2_timecourse_cluster_enrichment.csv") %>%
  filter(grepl("^Cluster \\d$", test), gene_set %in% enr_sets) %>%
  mutate(cluster = as.integer(sub("Cluster ", "", test)),
         l2oe = log2((overlap + 0.5) / (expected + 0.5)),
         sig = padj_BH < 0.05,
         gene_set = factor(gene_set, enr_sets),
         ylab = factor(sprintf("%s  %d", cluster_label, cluster),
                       rev(sprintf("%s  %d", cluster_label, cluster)[order(cluster)][!duplicated(sort(cluster))])))
stopifnot(nrow(enr) == 32L)
pE <- ggplot(enr, aes(gene_set, ylab)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.5, ymax = 1.5, fill = "#F0E442", alpha = 0.18) +
  geom_point(aes(size = 8 + 3.2 * overlap, fill = l2oe, colour = sig, stroke = ifelse(sig, 0.6, 0)), shape = 21) +
  geom_text(aes(label = overlap), nudge_x = 0.28, hjust = 0, size = fs(5.5), colour = ink2) +
  scale_size_area(max_size = 5.5, guide = "none") +
  scale_colour_manual(values = c(`TRUE` = ink, `FALSE` = "transparent"), guide = "none") +
  scale_fill_gradientn(colours = diverge, limits = c(-1.5, 1.5), oob = scales::squish,
                       breaks = seq(-1.5, 1.5, 0.5), name = expression(log[2] * "(observed / expected)")) +
  scale_x_discrete(labels = c("All drugs<br>(high conf.)", "Caspo-<br>fungin", "Mica-<br>fungin", "Amph. B"),
                   expand = expansion(add = c(0.45, 0.7))) +
  labs(x = NULL, y = "Time-course cluster", tag = "E") +
  guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5, barwidth = unit(3.2, "cm"),
                                barheight = unit(0.18, "cm"))) +
  theme_page +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 6.5, colour = ink),
        axis.text.x = element_markdown(size = 6.5, colour = ink, lineheight = 1.1),
        legend.position = "bottom", legend.text = element_text(size = 6, colour = ink2),
        legend.margin = margin(0, 0, 0, 0))

## ---- F: cluster 8 drug-tolerance program (meta-analysis panel C), genes as columns ----
hm <- read.csv("data/meta_analysis/panelC_cluster8_heatmap_values.csv") %>%  # written by pandas: True/False
  mutate(across(c(caspofungin, micafungin, amphotericin_b, padj_lt_0.05), ~ .x == "True"))
stopifnot(length(unique(hm$gene_id)) == 51L)
is_sys <- grepl("^C[1-7R]_\\d{5}[WC]$", hm$gene)
gene_lab <- unique(data.frame(row = hm$row, lab = ifelse(is_sys, hm$gene, paste0("*", hm$gene, "*"))))
gene_lab <- setNames(gene_lab$lab, gene_lab$row)
hm <- hm %>% mutate(x = factor(row, sort(unique(row))))
ko_names <- c(NRG = "*nrg1*Δ", STP = "*stp4*Δ", NDT = "*ndt80*Δ")  # same order as B-D
hm_theme <- theme_page +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(),
        axis.text.y = element_text(size = 5.5, colour = ink),
        axis.title.y = element_text(size = 6.5, colour = ink, angle = 0, vjust = 0.5, hjust = 1),
        legend.position = "right", legend.title = element_text(size = 6, colour = ink),
        legend.text = element_text(size = 5.5, colour = ink2), legend.margin = margin(0, 0, 0, 2),
        plot.margin = margin(1, 4, 1, 4))
bar <- function() guide_colourbar(title.position = "top", title.hjust = 0, barwidth = unit(0.18, "cm"),
                                  barheight = unit(0.95, "cm"))
tc_times <- c("5 h", "8 h", "11 h", "24 h", "48 h", "72 h")
# v9: KO vs WT rows on their own ramp (ColorBrewer PRGn: purple = down, green = up; same grey midpoint);
#     the WT time course keeps the red-blue ramp
diverge_ko <-c("#762A83", "#C2A5CF", "#EDEDED", "#A6DBA0", "#1B7837")
pF1 <- ggplot(filter(hm, block == "timecourse") %>% mutate(time = factor(time, rev(tc_times))),
              aes(x, time, fill = log2FC)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  scale_fill_gradientn(colours = diverge, limits = c(-4, 4), oob = scales::squish, breaks = c(-4, -2, 0, 2, 4),
                       name = expression(log[2] * "FC"), guide = bar()) +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = "Timecourse", tag = "F") +
  hm_theme + theme(plot.margin = margin(4, 4, 1, 4))
# v10: 72 h only, one row per KO (same top-to-bottom order as B-D)
ko_d <- filter(hm, block == "KO_vs_SN152", time == "72 h") %>%
  mutate(strain = factor(ko_names[strain], rev(ko_names)))
stopifnot(nrow(ko_d) == 3L * 51L)
pF2 <- ggplot(ko_d, aes(x, strain, fill = log2FC)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_point(data = filter(ko_d, is.na(log2FC)), shape = 4, size = 0.6, stroke = 0.3, colour = "grey60") +
  geom_point(data = filter(ko_d, padj_lt_0.05), shape = 16, size = 0.55, colour = ink) +
  scale_fill_gradientn(colours = diverge_ko, limits = c(-1.5, 1.5), oob = scales::squish, breaks = c(-1, 0, 1),
                       na.value = "white", name = expression(log[2] * "FC"), guide = bar()) +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = "Δ / WT\nat 72 h") +
  hm_theme + theme(axis.text.y = element_markdown(size = 6.5, colour = ink),
                   axis.title.y = element_text(size = 6.5, colour = ink, angle = 0, vjust = 0.5, hjust = 0.5,
                                               lineheight = 1.15, margin = margin(r = 4)))
cgd <- hm %>% distinct(row, x, caspofungin, micafungin, amphotericin_b) %>%
  tidyr::pivot_longer(c(caspofungin, micafungin, amphotericin_b), names_to = "drug", values_to = "hit") %>%
  mutate(drug = factor(drug, c("amphotericin_b", "micafungin", "caspofungin"), c("AmB", "Mica", "Casp")))
pF3 <- ggplot(filter(cgd, hit), aes(x, drug, fill = drug)) +
  geom_tile(width = 0.62, height = 0.5) +
  scale_fill_manual(values = c(Casp = "#0072B2", Mica = "#56B4E9", AmB = "#D55E00"), guide = "none") +
  scale_x_discrete(limits = levels(hm$x), labels = gene_lab, drop = FALSE) +
  scale_y_discrete(drop = FALSE) +
  labs(x = NULL, y = NULL) +
  hm_theme + theme(axis.text.x = element_markdown(size = 5.5, colour = ink, angle = 90, hjust = 1, vjust = 0.5),
                   plot.margin = margin(1, 4, 4, 4))
pF <- pF1 / pF2 / pF3 + plot_layout(heights = c(6, 3, 2.4))

## ---- assemble: 7.5 x 10 in ----
top <- pA + pB + pC + pD + wrap_elements(full = pE) +
  plot_layout(design = "ABCD\nEEEE", widths = c(0.82, 1, 1, 1), heights = c(1.15, 0.9))
fig <- wrap_elements(full = top) / pF + plot_layout(heights = c(6.3, 3.7))
ggsave(file.path(out_dir, "Figure_6_v10.png"), fig, width = 7.5, height = 10, dpi = 600, bg = "white")
ggsave(file.path(out_dir, "Figure_6_v10.pdf"), fig, width = 7.5, height = 10, bg = "white", device = cairo_pdf)

write.csv(qe_sum %>% select(knockout, qui_mean, exp_mean, mean_ratio, se, p_value, p_adj, star),
          file.path(out_dir, "Figure_6_v10_A_quiescent_over_exponential.csv"), row.names = FALSE)
write.csv(ix %>% filter(!is.na(category) | top10) %>% arrange(contrast, top_up_rank) %>%
            select(contrast, gene_id, gene, category, top10, top_up_rank, Mitophagy, `Autophagosome assembly`,
                   Autophagy, `Biofilm formation`, `Drug resistance`, log2FC, padj, direction, note),
          file.path(out_dir, "Figure_6_v10_BCD_highlighted_genes.csv"), row.names = FALSE)
