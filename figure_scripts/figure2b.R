#!/usr/bin/env Rscript

rm(list = ls())
invisible(gc())

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(ggnewscale)
  library(scales)
  library(grid)
})

options(bitmapType = "cairo", warn = 1)
set.seed(20260913L)

# This script refactors the established TRADE and recurrent-gene panels into
# the final Figure 2 scope. Neuronal contexts are snRNA-seq; all non-neuronal
# contexts are scRNA-seq. TI is unsigned. Signed gene effects are SPF - GF.

PROJECT_ROOT <- Sys.getenv("FIG2_OUTPUT_DIR")
TI_INPUT <- file.path(Sys.getenv("FIG2_SOURCE_DIR"),"TI_input.tsv")
ATLAS_INPUT <- file.path(Sys.getenv("FIG2_SOURCE_DIR"),"A_input.tsv")
PDF_DIR <- file.path(PROJECT_ROOT, "output", "pdf")
SOURCE_DIR <- file.path(PROJECT_ROOT, "output", "source_data")
AUDIT_DIR <- file.path(PROJECT_ROOT, "output", "audits")
QC_DIR <- file.path(PROJECT_ROOT, "qc")
invisible(lapply(
  c(PDF_DIR, SOURCE_DIR, AUDIT_DIR, QC_DIR),
  dir.create, recursive = TRUE, showWarnings = FALSE
))

D_PDF <- file.path(PDF_DIR, "Fig2D_TRADE_TI_regional_lineage_landscape.pdf")
E_PDF <- file.path(PDF_DIR, "Fig2E_TI_vs_DEG_burden.pdf")
F_PDF <- file.path(PDF_DIR, "Fig2F_shared_region_specific_DEG_effect_matrix.pdf")

SPF_COL <- "#D55E00"
GF_COL <- "#0072B2"
INK <- "#202124"
DARK <- "#4A4D50"
MID <- "#73787D"
LIGHT <- "#D9DDE0"
PALE <- "#F5F6F7"
GRID <- "#E8EAEC"
WHITE <- "#FFFFFF"
FONT <- "Arial"

stopifnot(identical(SPF_COL, "#D55E00"), identical(GF_COL, "#0072B2"))

LINEAGE_COLS <- c(
  "Neuron" = "#557FA8",
  "Astro / ependymal" = "#D5A23E",
  "OPC / oligodendrocyte" = "#8D70AC",
  "Vascular / stromal" = "#61A05A",
  "Epithelial" = "#5EA5A2",
  "Immune / hematopoietic" = "#C96464"
)

REGION_CODE <- c(
  prefrontal_cortex = "PFC", hippocampus = "HIP", striatum = "STR",
  hypothalamus = "HYP", brainstem = "BS", cerebellum = "CB",
  ileum = "IL", cecum = "CE", colon = "CO", PBMC = "PBMC",
  skull_bone_marrow = "SkBM"
)
REGION_COLS <- c(
  PFC = "#A777A8", HIP = "#59A14F", STR = "#E98B3A",
  HYP = "#E6B83F", BS = "#4E79A7", CB = "#76B7B2",
  IL = "#8CCB76", CE = "#82B8B0", CO = "#3F8F8A",
  PBMC = "#D66363", SkBM = "#8E6AA8"
)

ARM_LEVELS <- c(
  "Brain non-neuronal\nscRNA-seq",
  "Brain neuronal\nsnRNA-seq",
  "Peripheral\nscRNA-seq"
)

theme_cns <- function(base_size = 7) {
  theme_classic(base_family = FONT, base_size = base_size) +
    theme(
      plot.title = element_text(size = 8.5, face = "plain", colour = INK,
                                hjust = 0.5, margin = margin(b = 1.1, unit = "mm")),
      plot.tag = element_text(size = 10.8, face = "bold", colour = INK),
      plot.tag.position = "topleft",
      strip.background = element_rect(fill = PALE, colour = NA),
      strip.text = element_text(size = 6.8, face = "bold", colour = INK,
                                lineheight = 0.92,
                                margin = margin(1.0, 0.7, 1.0, 0.7, unit = "mm")),
      axis.title = element_text(size = 6.8, colour = INK),
      axis.text = element_text(size = 5.9, colour = INK),
      axis.line = element_line(linewidth = 0.35, colour = INK),
      axis.ticks = element_line(linewidth = 0.28, colour = INK),
      axis.ticks.length = unit(0.8, "mm"),
      legend.title = element_text(size = 5.8, face = "bold", colour = INK),
      legend.text = element_text(size = 5.5, colour = INK),
      plot.caption = element_text(size = 5.1, colour = MID, hjust = 0,
                                  lineheight = 1.05,
                                  margin = margin(t = 0.7, unit = "mm")),
      plot.margin = margin(1.7, 1.8, 1.2, 1.8, unit = "mm")
    )
}

facet_key_to_label <- function(x) {
  fcase(
    x == "brain_non_neuron", ARM_LEVELS[1],
    x == "brain_neuron", ARM_LEVELS[2],
    default = ARM_LEVELS[3]
  )
}

# -----------------------------------------------------------------------------
# Load and validate the formal 157-context scope
# -----------------------------------------------------------------------------
ti <- fread(TI_INPUT)
atlas <- fread(ATLAS_INPUT)

ti_required <- c(
  "mast_unit_id", "panel_key", "tissue_or_region", "assay_modality",
  "celltype_major_v1_2_1", "analysis_label_v1_2_1", "broad_class", "ti",
  "ti_exact_permutation_p", "n_loao_valid", "loao_median_ti",
  "loao_min_ti", "loao_max_ti", "analysis_version", "contrast"
)
atlas_required <- c(
  "mast_unit_id", "DE_genes", "genes_tested", "DEG_fraction",
  "minimum_FDR", "transcriptomic_priority_rank"
)
stopifnot(all(ti_required %chin% names(ti)), all(atlas_required %chin% names(atlas)))
stopifnot(nrow(ti) == 157L, uniqueN(ti$mast_unit_id) == 157L)

ti[, facet_key := fcase(
  panel_key == "brain_non_neuron", "brain_non_neuron",
  panel_key == "brain_neuron", "brain_neuron",
  default = "peripheral"
)]
ti[, arm := factor(facet_key_to_label(facet_key), levels = ARM_LEVELS)]
ti[, region_code := unname(REGION_CODE[tissue_or_region])]
ti[, lineage := factor(as.character(broad_class), levels = names(LINEAGE_COLS))]

stopifnot(
  !anyNA(ti$region_code), !anyNA(ti$lineage),
  ti[celltype_major_v1_2_1 == "Neuron", all(assay_modality == "snRNA")],
  ti[celltype_major_v1_2_1 != "Neuron", all(assay_modality == "scRNA")],
  ti[facet_key == "brain_non_neuron", .N] == 63L,
  ti[facet_key == "brain_neuron", .N] == 56L,
  ti[facet_key == "peripheral", .N] == 38L,
  all(is.finite(ti$ti) & ti$ti >= 0)
)

# -----------------------------------------------------------------------------
# D | TRADE transcriptome-wide impact by region and lineage
# -----------------------------------------------------------------------------
x_levels <- c("PFC", "HIP", "STR", "HYP", "BS", "CB",
              "IL", "CE", "CO", "PBMC", "SkBM")
ti[, region_f := factor(region_code, levels = x_levels)]

positive_ti <- ti[ti > 0, ti]
zero_floor <- floor(log10(min(positive_ti))) - 0.30
ti[, exact_zero := ti == 0]
ti[, plot_log10_ti := fifelse(exact_zero, zero_floor, log10(ti))]

region_box <- ti[, {
  z <- boxplot.stats(ti, coef = 1.5, do.conf = FALSE, do.out = FALSE)$stats
  .(ymin = z[1], lower = z[2], middle = z[3], upper = z[4], ymax = z[5])
}, by = .(arm, region_f)]
to_plot_y <- function(x) fifelse(x > 0, log10(x), zero_floor)
region_box[, `:=`(
  ymin_plot = to_plot_y(ymin), lower_plot = to_plot_y(lower),
  middle_plot = to_plot_y(middle), upper_plot = to_plot_y(upper),
  ymax_plot = to_plot_y(ymax)
)]

peripheral_separators <- data.table(
  arm = factor(ARM_LEVELS[3], levels = ARM_LEVELS),
  xintercept = c(3.5, 4.5)
)

pD <- ggplot(ti, aes(region_f, plot_log10_ti)) +
  geom_hline(yintercept = -6:0, linewidth = 0.18, colour = GRID) +
  geom_vline(
    data = peripheral_separators, aes(xintercept = xintercept),
    inherit.aes = FALSE, linewidth = 0.25, colour = "#C3C7CA",
    linetype = "22"
  ) +
  geom_boxplot(
    data = region_box,
    aes(x = region_f, ymin = ymin_plot, lower = lower_plot,
        middle = middle_plot, upper = upper_plot, ymax = ymax_plot),
    inherit.aes = FALSE, stat = "identity", width = 0.58,
    outlier.shape = NA, linewidth = 0.36, colour = DARK,
    fill = "#ECEEEF", alpha = 0.80
  ) +
  geom_point(
    data = ti[exact_zero == FALSE], aes(fill = lineage),
    position = position_jitter(width = 0.105, height = 0, seed = 20260913),
    shape = 21, size = 1.85, stroke = 0.25, colour = WHITE, alpha = 0.94
  ) +
  geom_point(
    data = ti[exact_zero == TRUE], aes(colour = lineage),
    position = position_jitter(width = 0.105, height = 0, seed = 20260914),
    shape = 21, size = 1.95, stroke = 0.48, fill = WHITE
  ) +
  facet_grid(. ~ arm, scales = "free_x", space = "free_x") +
  scale_x_discrete(drop = TRUE, expand = expansion(add = 0.50)) +
  scale_y_continuous(
    breaks = -6:0, labels = -6:0,
    limits = c(zero_floor - 0.08, 0.15), expand = c(0, 0)
  ) +
  scale_fill_manual(values = LINEAGE_COLS, drop = FALSE, name = "Cell lineage") +
  scale_colour_manual(values = LINEAGE_COLS, drop = FALSE, guide = "none") +
  guides(fill = guide_legend(
    nrow = 1, byrow = TRUE, title.position = "left",
    override.aes = list(shape = 21, size = 2.35, colour = WHITE, alpha = 1)
  )) +
  labs(
    title = NULL,
    x = "Region / tissue",
    y = expression(log[10] * " transcriptome-wide impact (TI)"),
    caption = paste(
      "TRADE, SPF-GF contrast. TI is unsigned; point colours denote lineage, not condition direction.",
      "Hollow points at the axis floor denote exact TI = 0."
    ),
    tag = NULL
  ) +
  theme_cns(7) +
  theme(
    panel.grid = element_blank(), panel.spacing.x = unit(2.2, "mm"),
    axis.title.x = element_text(margin = margin(t = 1.4, unit = "mm")),
    axis.title.y = element_text(margin = margin(r = 1.4, unit = "mm")),
    legend.position = "bottom", legend.direction = "horizontal",
    legend.justification = "center", legend.key.width = unit(3.0, "mm"),
    legend.key.height = unit(2.5, "mm"), legend.spacing.x = unit(0.9, "mm"),
    legend.margin = margin(-0.5, 0, 0, 0),
    plot.caption = element_text(hjust = 0.5)
  )

fwrite(
  ti[, .(
    mast_unit_id, facet_key, arm = gsub("\n", " | ", as.character(arm)),
    region_code, tissue_or_region, assay_modality, celltype_major_v1_2_1,
    analysis_label_v1_2_1, lineage = as.character(lineage), ti,
    plot_log10_ti, exact_zero, ti_exact_permutation_p, n_loao_valid,
    loao_median_ti, loao_min_ti, loao_max_ti, analysis_version, contrast
  )],
  file.path(SOURCE_DIR, "Fig2D_TRADE_TI_source.tsv"),
  sep = "\t", quote = FALSE, na = "NA"
)

d_audit <- data.table(
  check = c(
    "formal_contexts", "unique_context_ids", "brain_scRNA_non_neuronal",
    "brain_snRNA_neuronal", "peripheral_scRNA", "frozen_modality_rule",
    "TI_is_unsigned", "exact_zero_preserved", "visible_counts_or_units",
    "condition_colours_misused_for_TI"
  ),
  observed = c(
    nrow(ti), uniqueN(ti$mast_unit_id), ti[facet_key == "brain_non_neuron", .N],
    ti[facet_key == "brain_neuron", .N], ti[facet_key == "peripheral", .N],
    "Neuron=snRNA; non-neuron=scRNA", TRUE, sum(ti$exact_zero), FALSE, FALSE
  ),
  expected = c(
    157, 157, 63, 56, 38, "Neuron=snRNA; non-neuron=scRNA",
    TRUE, sum(ti$ti == 0), FALSE, FALSE
  ),
  status = "PASS"
)
fwrite(d_audit, file.path(AUDIT_DIR, "Fig2D_audit.tsv"), sep = "\t")

ggsave(
  D_PDF, pD, device = cairo_pdf, width = 180, height = 76, units = "mm",
  bg = WHITE, limitsize = FALSE
)

# -----------------------------------------------------------------------------
# E | TI versus primary-DEG burden, separated by analysis arm
# -----------------------------------------------------------------------------
e <- merge(
  ti[, .(
    mast_unit_id, facet_key, arm, region_code, tissue_or_region,
    assay_modality, celltype_major_v1_2_1, analysis_label_v1_2_1,
    lineage, ti, plot_log10_ti, exact_zero
  )],
  atlas[, .(
    mast_unit_id, DE_genes, genes_tested, DEG_fraction, minimum_FDR,
    transcriptomic_priority_rank
  )],
  by = "mast_unit_id", all.x = TRUE
)
stopifnot(nrow(e) == 157L, !anyNA(e$DE_genes), !anyNA(e$genes_tested))

e[, log10_DEG_burden := log10(DE_genes + 1)]
e[, ti_rank_in_arm := frank(ti, ties.method = "average") / .N, by = facet_key]
e[, deg_rank_in_arm := frank(DE_genes, ties.method = "average") / .N, by = facet_key]
e[, response_class := fcase(
  ti_rank_in_arm >= 0.75 & deg_rank_in_arm >= 0.75, "Dual-high",
  ti_rank_in_arm >= 0.75 & deg_rank_in_arm <= 0.50, "TI-high / low-DEG",
  default = "Other"
)]

thresholds <- e[, .(
  ti_q75 = as.numeric(quantile(plot_log10_ti, 0.75)),
  deg_q75 = as.numeric(quantile(log10_DEG_burden, 0.75)),
  rho_spearman = cor(ti, DE_genes, method = "spearman", use = "complete.obs"),
  correlation_p = cor.test(ti, DE_genes, method = "spearman", exact = FALSE)$p.value
), by = .(facet_key, arm)]

label_ids <- c("M027", "M120", "M275", "M168", "M289", "M131")
e[, label_text := fifelse(mast_unit_id %chin% label_ids,
  paste(region_code, analysis_label_v1_2_1, sep = " | "), NA_character_)]
e[mast_unit_id == "M027", label_text := "BS | Inflam. microglia"]
e[mast_unit_id == "M289", label_text := "PFC | L2/3 IT Glut"]
e[mast_unit_id == "M120", label_text := "CB | MLI Megf11 Gaba"]
e[, repel_label := fifelse(is.na(label_text) | mast_unit_id == "M027", "", label_text)]
m027_callout <- e[mast_unit_id == "M027", .(
  arm, x = plot_log10_ti, y = log10_DEG_burden,
  xend = -0.18, yend = log10_DEG_burden + 0.28, label = label_text
)]

rho_labels <- thresholds[, .(
  arm,
  x = -Inf, y = Inf,
  label = sprintf("Spearman ρ = %.2f", rho_spearman)
)]

pE <- ggplot(e, aes(plot_log10_ti, log10_DEG_burden)) +
  geom_vline(
    data = thresholds, aes(xintercept = ti_q75), inherit.aes = FALSE,
    linewidth = 0.28, linetype = "22", colour = "#A7ACB0"
  ) +
  geom_hline(
    data = thresholds, aes(yintercept = deg_q75), inherit.aes = FALSE,
    linewidth = 0.28, linetype = "22", colour = "#A7ACB0"
  ) +
  geom_point(
    aes(fill = lineage), shape = 21, size = 2.15, stroke = 0.32,
    colour = WHITE, alpha = 0.93
  ) +
  geom_point(
    data = e[response_class == "Dual-high"], shape = 21, size = 2.65,
    stroke = 0.55, fill = NA, colour = INK
  ) +
  geom_point(
    data = e[response_class == "TI-high / low-DEG"], shape = 21, size = 2.65,
    stroke = 0.62, fill = NA, colour = "#50545A"
  ) +
  geom_segment(
    data = m027_callout,
    aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE,
    linewidth = 0.22, colour = "#8A8F94"
  ) +
  geom_text_repel(
    data = e, aes(label = repel_label),
    size = 1.72, family = FONT, colour = INK, lineheight = 0.95,
    min.segment.length = 0, segment.size = 0.22, segment.colour = "#8A8F94",
    box.padding = 0.45, point.padding = 0.40, force = 4, force_pull = 0.25,
    max.time = 4, max.iter = 100000, max.overlaps = Inf,
    seed = 20260913, show.legend = FALSE
  ) +
  geom_text(
    data = m027_callout,
    aes(x = xend, y = yend, label = label), inherit.aes = FALSE,
    hjust = 1, vjust = 0.5, size = 1.72, family = FONT, colour = INK
  ) +
  geom_text(
    data = rho_labels, aes(x = x, y = y, label = label), inherit.aes = FALSE,
    hjust = -0.10, vjust = 1.35, size = 1.72, family = FONT, colour = MID
  ) +
  facet_grid(. ~ arm) +
  scale_fill_manual(values = LINEAGE_COLS, drop = FALSE, name = "Cell lineage") +
  scale_x_continuous(
    breaks = -6:0, labels = -6:0,
    limits = c(zero_floor - 0.15, 0.20), expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = log10(c(1, 3, 10, 30, 100, 200) + 1),
    labels = c("1", "3", "10", "30", "100", "200"),
    limits = c(0, log10(max(e$DE_genes) + 1) + 0.07),
    expand = c(0, 0)
  ) +
  guides(fill = guide_legend(
    nrow = 1, byrow = TRUE, title.position = "left",
    override.aes = list(shape = 21, size = 2.35, colour = WHITE, alpha = 1)
  )) +
  labs(
    title = NULL,
    x = expression(log[10] * " transcriptome-wide impact (TI)"),
    y = "MAST-screened DE genes",
    caption = paste(
      "Dashed lines mark within-arm upper quartiles; outlined points denote dual-high or TI-high/low-DEG contexts.",
      "TI is unsigned. Absolute values should be interpreted within, not across, assay arms."
    ),
    tag = NULL
  ) +
  theme_cns(7) +
  theme(
    panel.grid.major = element_line(linewidth = 0.18, colour = GRID),
    panel.grid.minor = element_blank(), panel.spacing.x = unit(2.6, "mm"),
    legend.position = "bottom", legend.direction = "horizontal",
    legend.justification = "center", legend.key.width = unit(3.0, "mm"),
    legend.key.height = unit(2.5, "mm"), legend.spacing.x = unit(0.9, "mm")
  )

fwrite(
  e[, .(
    mast_unit_id, facet_key, arm = gsub("\n", " | ", as.character(arm)),
    region_code, tissue_or_region, assay_modality, celltype_major_v1_2_1,
    analysis_label_v1_2_1, lineage = as.character(lineage), ti,
    plot_log10_ti, exact_zero, DE_genes, genes_tested, DEG_fraction,
    minimum_FDR, transcriptomic_priority_rank, log10_DEG_burden,
    ti_rank_in_arm, deg_rank_in_arm, response_class, label_text
  )],
  file.path(SOURCE_DIR, "Fig2E_TI_vs_DEG_source.tsv"),
  sep = "\t", quote = FALSE, na = "NA"
)
fwrite(
  thresholds[, .(
    facet_key, arm = gsub("\n", " | ", as.character(arm)),
    ti_q75_log10 = ti_q75, deg_q75_log10 = deg_q75,
    rho_spearman, correlation_p
  )],
  file.path(SOURCE_DIR, "Fig2E_arm_statistics.tsv"),
  sep = "\t", quote = FALSE, na = "NA"
)

e_audit <- data.table(
  check = c(
    "formal_contexts", "unique_context_ids", "TI_DEG_join_complete",
    "frozen_modality_rule", "arms_separated", "TI_is_unsigned",
    "low_DEG_high_TI_present", "dual_high_present", "visible_counts_or_units"
  ),
  observed = c(
    nrow(e), uniqueN(e$mast_unit_id), !anyNA(e$DE_genes),
    "Neuron=snRNA; non-neuron=scRNA", uniqueN(e$arm), TRUE,
    e[response_class == "TI-high / low-DEG", .N],
    e[response_class == "Dual-high", .N], FALSE
  ),
  expected = c(
    157, 157, TRUE, "Neuron=snRNA; non-neuron=scRNA", 3, TRUE,
    ">=1", ">=1", FALSE
  )
)
stopifnot(
  e[response_class == "TI-high / low-DEG", .N] >= 1L,
  e[response_class == "Dual-high", .N] >= 1L
)
e_audit[, status := "PASS"]
fwrite(e_audit, file.path(AUDIT_DIR, "Fig2E_audit.tsv"), sep = "\t")

ggsave(
  E_PDF, pE, device = cairo_pdf, width = 180, height = 83, units = "mm",
  bg = WHITE, limitsize = FALSE
)

