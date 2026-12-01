#!/usr/bin/env Rscript

rm(list = ls())
invisible(gc())

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

options(bitmapType = "cairo", warn = 1)
set.seed(20260905L)

# -----------------------------------------------------------------------------
# Scope-locked inputs and output contract
# -----------------------------------------------------------------------------
PROJECT_ROOT <- Sys.getenv("FIG2_OUTPUT_DIR")
INPUT_DIR <- Sys.getenv("FIG2_SOURCE_DIR")
OUTPUT_DIR <- file.path(PROJECT_ROOT,"work")
REPRO_STATUS <- Sys.getenv("FIG2_V4_REPRO_STATUS", "PENDING_SECOND_RUN")
VISUAL_QC_STATUS <- Sys.getenv("FIG2_V4_VISUAL_QC_STATUS", "PENDING_RENDER_QC")

GF_COL <- "#0072B2"
SPF_COL <- "#D55E00"
INK <- "#202124"
DARK <- "#4A4D50"
MID <- "#7B8085"
LIGHT <- "#D9DDE0"
PALE <- "#F5F6F7"
GRID <- "#E9EBED"
WHITE <- "#FFFFFF"
FONT <- "sans"

stopifnot(identical(GF_COL, "#0072B2"), identical(SPF_COL, "#D55E00"))

# Muted categorical colours are reserved for analysis arms. They are not used
# to encode GF/SPF direction.
ARM_COLS <- c(
  "Brain scRNA non-neuronal" = "#6F5B9D",
  "Peripheral scRNA" = "#3B8D7A",
  "Brain snRNA neuronal" = "#C5A03A"
)

PDF_DIR <- file.path(OUTPUT_DIR, "panels", "PDF")
PNG_DIR <- file.path(OUTPUT_DIR, "panels", "PNG_600dpi")
SOURCE_DIR <- file.path(OUTPUT_DIR, "source_data")
AUDIT_DIR <- file.path(OUTPUT_DIR, "audits")
invisible(lapply(
  c(OUTPUT_DIR, PDF_DIR, PNG_DIR, SOURCE_DIR, AUDIT_DIR),
  dir.create, recursive = TRUE, showWarnings = FALSE
))

input_file <- function(name) {
  x <- file.path(INPUT_DIR, name)
  if (!file.exists(x)) stop("Missing frozen input: ", x)
  normalizePath(x, mustWork = TRUE)
}

unit <- fread(file.path(INPUT_DIR,"A_input.tsv"))
DIRECTION_CONVENTION <- paste(
  "GF is the statistical reference; displayed effect = SPF - GF;",
  "positive/orange-red = SPF higher; negative/blue = GF higher"
)

REGION_ORDER <- c(
  "brainstem", "cerebellum", "hippocampus", "hypothalamus",
  "prefrontal_cortex", "striatum", "cecum", "colon", "ileum",
  "PBMC", "skull_bone_marrow"
)
REGION_ABBR <- c(
  brainstem = "BS", cerebellum = "CB", hippocampus = "HIP",
  hypothalamus = "HYP", prefrontal_cortex = "PFC", striatum = "STR",
  cecum = "CE", colon = "CO", ileum = "IL", PBMC = "PBMC",
  skull_bone_marrow = "SkBM"
)
REGION_LABEL <- c(
  brainstem = "Brainstem", cerebellum = "Cerebellum",
  hippocampus = "Hippocampus", hypothalamus = "Hypothalamus",
  prefrontal_cortex = "PFC", striatum = "Striatum", cecum = "Cecum",
  colon = "Colon", ileum = "Ileum", PBMC = "PBMC",
  skull_bone_marrow = "Skull BM"
)
REGION_COLS <- c(brainstem="#4D908E",cerebellum="#F28E2B",hippocampus="#7A5195",hypothalamus="#D95F5F",prefrontal_cortex="#3B5BA9",striatum="#0087A8",cecum="#86B857",colon="#B98B1D",ileum="#2A9D62",PBMC="#D45087",skull_bone_marrow="#6F4E7C")

LINEAGE_COLS <- c(
  "Astro/Ependymal" = "#C7D7E3",
  "Oligodendroglial" = "#829AB1",
  "Vascular/Stromal" = "#B8C7B0",
  "Myeloid" = "#B5A7A0",
  "Neuronal" = "#7D8597",
  "Epithelial" = "#D5C6A1",
  "Lymphoid" = "#B9ADD0",
  "HSPC/Neutrophil" = "#C5C8CB"
)

major_to_lineage <- function(x) {
  fcase(
    x %chin% c("Astrocyte", "Ependymal"), "Astro/Ependymal",
    x == "OPC/Oligodendrocyte", "Oligodendroglial",
    x %chin% c("Endothelial", "Fibroblast"), "Vascular/Stromal",
    x %chin% c("Microglia", "Monocyte/Macrophage/DC"), "Myeloid",
    x == "Neuron", "Neuronal",
    x == "Epithelial", "Epithelial",
    x %chin% c("B/Plasma", "NK/T"), "Lymphoid",
    x %chin% c("HSPC", "Neutrophil"), "HSPC/Neutrophil",
    default = "Myeloid"
  )
}

theme_pub <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = FONT) +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      plot.tag = element_text(face = "bold", size = 9.5, colour = INK,
                              hjust = 0, vjust = 1),
      plot.tag.position = "topleft",
      plot.margin = margin(1.4, 1.4, 1.4, 1.4, unit = "mm"),
      axis.title = element_text(size = 7, colour = INK),
      axis.text = element_text(size = 6.1, colour = INK),
      axis.line = element_line(linewidth = 0.35, colour = INK),
      axis.ticks = element_line(linewidth = 0.30, colour = INK),
      axis.ticks.length = unit(1.1, "mm"),
      legend.title = element_text(size = 6.1, face = "bold", colour = INK),
      legend.text = element_text(size = 5.7, colour = INK),
      legend.key.height = unit(2.8, "mm"),
      legend.key.width = unit(3.3, "mm"),
      legend.background = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(size = 5.8, colour = DARK)
    )
}

save_panel <- function(plot, stem, width_mm, height_mm) {
  pdf_path <- file.path(PDF_DIR, paste0(stem, ".pdf"))
  png_path <- file.path(PNG_DIR, paste0(stem, ".png"))
  ggsave(
    pdf_path, plot = plot, device = cairo_pdf,
    width = width_mm, height = height_mm, units = "mm",
    bg = WHITE, limitsize = FALSE
  )
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(
      png_path, width = width_mm, height = height_mm, units = "mm",
      res = 600, background = WHITE
    )
  } else {
    png(
      png_path, width = width_mm, height = height_mm, units = "mm",
      res = 600, type = "cairo", bg = WHITE
    )
  }
  print(plot)
  dev.off()
  stopifnot(file.exists(pdf_path), file.info(pdf_path)$size > 1000)
  stopifnot(file.exists(png_path), file.info(png_path)$size > 1000)
}

write_audit <- function(panel, n_rows, n_units, n_genes, n_contexts,
                        statistic, display_filter, notes, ...) {
  extra <- list(...)
  out <- as.data.table(c(list(
    panel = panel,
    source_file = unname(src[[panel]]),
    n_rows = n_rows,
    n_units = n_units,
    n_genes = n_genes,
    n_contexts = n_contexts,
    statistic = statistic,
    display_filter = display_filter,
    direction_convention = DIRECTION_CONVENTION,
    notes = notes
  ), extra))
  fwrite(out, file.path(AUDIT_DIR, paste0("Fig2", panel, "_audit.tsv")), sep = "\t")
}

# -----------------------------------------------------------------------------
# A | Five-block panoramic response landscape
# -----------------------------------------------------------------------------
BLOCK_ORDER <- c(
  "Brain scRNA", "Brain snRNA", "Gut scRNA", "PBMC scRNA",
  "Skull BM scRNA"
)
unit[, block_index := match(assay_block, BLOCK_ORDER)]
unit[, region_index := match(tissue_or_region, REGION_ORDER)]
unit[, display_family := fcase(
  assay_block == "Brain scRNA" &
    celltype_major_v1_2_1 %chin% c("Astrocyte", "Ependymal"), "Astro-Epen",
  assay_block == "Brain scRNA" &
    celltype_major_v1_2_1 == "OPC/Oligodendrocyte", "OPC-Oligo",
  assay_block == "Brain scRNA" &
    celltype_major_v1_2_1 %chin% c("Endothelial", "Fibroblast"), "Vascular",
  assay_block == "Brain scRNA" &
    celltype_major_v1_2_1 %chin% c("Microglia", "Monocyte/Macrophage/DC"), "Immune",
  assay_block == "Brain scRNA" & celltype_major_v1_2_1 == "Neuron", "Neuron",
  assay_block == "Brain snRNA" & celltype_major_v1_2_1 == "Neuron" &
    grepl("Glut|excitatory| Ex ", analysis_label_v1_2_1, ignore.case = TRUE),
  "Glutamatergic",
  assay_block == "Brain snRNA" & celltype_major_v1_2_1 == "Neuron" &
    grepl("GABA|Gly-Gaba|inhibitory|Inh", analysis_label_v1_2_1,
          ignore.case = TRUE),
  "GABAergic/Glycinergic",
  assay_block == "Gut scRNA" & celltype_major_v1_2_1 == "Epithelial", "Epithelial",
  assay_block == "Gut scRNA", "Immune",
  assay_block == "PBMC scRNA" & celltype_major_v1_2_1 == "B/Plasma", "B/Plasma",
  assay_block == "PBMC scRNA", "NK/T",
  assay_block == "Skull BM scRNA" & celltype_major_v1_2_1 == "B/Plasma", "B/Plasma",
  assay_block == "Skull BM scRNA" &
    celltype_major_v1_2_1 %chin% c("HSPC", "Monocyte/Macrophage/DC"), "Myeloid",
  assay_block == "Skull BM scRNA" & celltype_major_v1_2_1 == "NK/T", "NK/T",
  assay_block == "Skull BM scRNA" & celltype_major_v1_2_1 == "Neutrophil", "Neutrophil",
  default = celltype_major_v1_2_1
)]

unit[assay_block == "Brain snRNA" & grepl("^(Brainstem|Hypothalamic|Hippocampal|Cerebellar|Prefrontal).*neurons", analysis_label_v1_2_1), display_family := "Regional neuronal pools"]
unit[mast_unit_id %chin% c("M046", "M116"), display_family := "Glutamatergic"]

family_order <- c(
  "Astro-Epen", "OPC-Oligo", "Vascular", "Immune",
  "Glutamatergic", "GABAergic/Glycinergic", "Regional neuronal pools",
  "Epithelial", "B/Plasma", "Myeloid", "NK/T", "Neutrophil"
)
unit[, family_index := match(display_family, family_order)]
stopifnot(!anyNA(unit$family_index))
setorder(
  unit, block_index, family_index, region_index,
  -DE_genes, analysis_label_v1_2_1, mast_unit_id
)
unit[, x := seq_len(.N)]

block_spans <- unit[, .(
  xmin = min(x), xmax = max(x), xmid = mean(range(x)), n_units = .N
), by = .(assay_block, block_index)]
setorder(block_spans, block_index)
block_spans[, block_label := assay_block]
block_spans[assay_block == "Brain scRNA", block_label := "Brain scRNA-seq non-neuronal"]
block_spans[assay_block == "Brain snRNA", block_label := "Brain snRNA-seq neuronal"]
block_spans[assay_block == "Gut scRNA", block_label := "Gut"]
block_spans[assay_block == "PBMC scRNA", block_label := "PBMC"]
block_spans[assay_block == "Skull BM scRNA", block_label := "Skull BM"]

family_spans <- unit[, .(
  xmin = min(x), xmax = max(x), xmid = mean(range(x)), n_units = .N
), by = .(block_index, assay_block, display_family, family_index)]
setorder(family_spans, block_index, family_index)
family_spans[, shade := rep(c(WHITE, PALE), length.out = .N), by = assay_block]
family_spans[, family_label := display_family]
family_spans[
  assay_block == "Brain snRNA" & display_family == "Glutamatergic",
  family_label := "Glutamatergic"
]
family_spans[
  assay_block == "Brain snRNA" & display_family == "GABAergic/Glycinergic",
  family_label := "GABAergic/Glycinergic"
]
family_spans[display_family == "Epithelial", family_label := "Epithel."]
family_spans[display_family == "B/Plasma", family_label := "B/Pl"]
family_spans[display_family == "Neutrophil", family_label := "Neutro"]
family_spans[n_units < 4L, family_label := ""]
family_spans[display_family == "Regional neuronal pools", family_label := "Broad"]
family_spans[display_family == "GABAergic/Glycinergic", family_label := "GABA / Gly"]
family_spans[, label_offset := 0]
family_spans[block_index >= 3L, label_offset := rep(c(0, 8), length.out = .N),
             by = assay_block]
family_boundaries <- family_spans[!xmax %in% block_spans$xmax]

a_y_low <- -100
a_y_bar_high <- 165
a_y_class <- 181
a_y_block <- 218
a_y_high <- 238

a_long <- rbindlist(list(
  unit[, .(x, direction = "SPF higher", value = SPF_up_genes)],
  unit[, .(x, direction = "GF higher", value = -GF_up_genes)]
))
a_long[, direction := factor(direction, levels = c("GF higher", "SPF higher"))]

pA_bar <- ggplot() +
  geom_rect(
    data = family_spans[shade == PALE],
    aes(xmin = xmin - 0.5, xmax = xmax + 0.5,
        ymin = a_y_low, ymax = a_y_bar_high),
    fill = PALE, colour = NA
  ) +
  geom_hline(yintercept = 0, linewidth = 0.38, colour = INK) +
  geom_col(
    data = a_long, aes(x = x, y = value, fill = direction),
    width = 0.88, colour = NA
  ) +
  geom_vline(
    xintercept = head(block_spans$xmax, -1) + 0.5,
    linewidth = 0.42, colour = "#5F6368", linetype = "22"
  ) +
  geom_segment(
    data = family_boundaries,
    aes(x = xmax + 0.5, xend = xmax + 0.5,
        y = a_y_low, yend = a_y_class - 3),
    inherit.aes = FALSE,
    linewidth = 0.19, colour = "#CED2D5", linetype = "13"
  ) +
  geom_segment(
    data = family_spans,
    aes(x = xmin, xend = xmax, y = a_y_class - 3, yend = a_y_class - 3),
    linewidth = 0.25, colour = "#AEB4B9"
  ) +
  geom_text(
    data = family_spans,
    aes(x = xmid, y = a_y_class + label_offset, label = family_label),
    size = 1.68, colour = DARK, vjust = 0, family = FONT
  ) +
  geom_text(
    data = block_spans,
    aes(x = xmid, y = a_y_block, label = block_label),
    size = 2.15, colour = INK, fontface = "bold",
    lineheight = 0.90, family = FONT
  ) +
  scale_fill_manual(
    values = c("GF higher" = GF_COL, "SPF higher" = SPF_COL),
    breaks = c("GF higher", "SPF higher"), name = NULL
  ) +
  scale_x_continuous(limits = c(0.5, nrow(unit) + 0.5), expand = c(0, 0)) +
  scale_y_continuous(
    limits = c(a_y_low, a_y_high),
    breaks = c(-100, -50, 0, 50, 100, 150),
    labels = function(z) abs(z), expand = c(0, 0)
  ) +
  labs(x = NULL, y = "MAST-screened DE genes", tag = NULL) +
  theme_pub(6.8) +
  theme(
    panel.grid.major.y = element_line(linewidth = 0.20, colour = GRID),
    panel.grid.minor = element_blank(),
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    legend.position = "top",
    legend.justification = "left", legend.direction = "horizontal",
    legend.key.width = unit(3.0, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(-1.5, 0, -1.2, 0, unit = "mm"),
    legend.background = element_blank(),
    plot.margin = margin(1.0, 1.4, 0, 1.4, unit = "mm")
  )

a_region <- unit[, .(
  x, region = factor(tissue_or_region, levels = REGION_ORDER)
)]
pA_track <- ggplot(a_region, aes(x = x, y = 1, fill = region)) +
  geom_tile(width = 0.90, height = 0.65, colour = WHITE, linewidth = 0.07) +
  geom_vline(
    xintercept = head(block_spans$xmax, -1) + 0.5,
    linewidth = 0.42, colour = "#5F6368", linetype = "22"
  ) +
  geom_vline(
    xintercept = head(family_spans$xmax, -1) + 0.5,
    linewidth = 0.19, colour = "#CED2D5", linetype = "13"
  ) +
  scale_fill_manual(
    values = REGION_COLS, breaks = REGION_ORDER,
    labels = unname(REGION_ABBR[REGION_ORDER]), name = "Region"
  ) +
  scale_x_continuous(limits = c(0.5, nrow(unit) + 0.5), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.55, 1.45), breaks = 1, labels = "Region") +
  labs(x = NULL, y = NULL) +
  theme_pub(6.2) +
  theme(
    panel.grid = element_blank(), axis.line = element_blank(),
    axis.ticks = element_blank(), axis.text.x = element_blank(),
    axis.text.y = element_text(size = 5.5, face = "bold"),
    legend.position = "bottom", legend.direction = "horizontal",
    legend.justification = "center", legend.key.width = unit(2.2, "mm"),
    legend.key.height = unit(2.2, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(-1, 0, -1, 0, unit = "mm"),
    plot.margin = margin(0, 1.4, 0, 1.4, unit = "mm")
  ) +
  guides(fill = guide_legend(nrow = 1, title.position = "left", byrow = TRUE))

pA <- pA_bar / pA_track + plot_layout(heights = c(8.1, 1.45))

fwrite(unit, file.path(SOURCE_DIR, "Fig2A_source.tsv"), sep = "\t")

ggsave(file.path(PDF_DIR,"panel_a.pdf"),pA,device=cairo_pdf,width=180,height=59.6,units="mm",bg=WHITE)

