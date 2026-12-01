#!/usr/bin/env python3
"""Build publication-ready neuronal marker-validation Extended Data panels."""

from __future__ import annotations

from pathlib import Path
import math
import re
import textwrap

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SERVER = ROOT / "source_data"
INPUT = ROOT / "input"
SOURCE = ROOT / "source_data"
PDF = ROOT / "output" / "pdf"

REGION_ORDER = [
    "prefrontal_cortex",
    "hippocampus",
    "striatum",
    "hypothalamus",
    "brainstem",
    "cerebellum",
]
REGION_LABEL = {
    "prefrontal_cortex": "Prefrontal cortex",
    "hippocampus": "Hippocampus",
    "striatum": "Striatum",
    "hypothalamus": "Hypothalamus",
    "brainstem": "Brainstem",
    "cerebellum": "Cerebellum",
}
REGION_ABBR = {
    "prefrontal_cortex": "PFC",
    "hippocampus": "HIP",
    "striatum": "STR",
    "hypothalamus": "HYP",
    "brainstem": "BS",
    "cerebellum": "CB",
}
REGION_COLORS = {
    "prefrontal_cortex": "#6A5ACD",
    "hippocampus": "#4F9D69",
    "striatum": "#C15C8A",
    "hypothalamus": "#7F7F7F",
    "brainstem": "#2A9D8F",
    "cerebellum": "#A67C52",
}
TEXT = "#202124"
MUTED = "#666666"
GRID = "#E6E6E6"
PALE = "#F5F6F7"
MARKER_CMAP = LinearSegmentedColormap.from_list(
    "marker_expression", ["#F7F7F5", "#D9E7E3", "#77B5A8", "#006D5B"]
)
GO_CMAP = LinearSegmentedColormap.from_list(
    "go_significance", ["#E8EEF4", "#86AFC9", "#2B6F9B", "#173B57"]
)


def configure_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 6.2,
            "axes.titlesize": 7.2,
            "axes.labelsize": 6.2,
            "xtick.labelsize": 5.4,
            "ytick.labelsize": 5.4,
            "axes.linewidth": 0.55,
            "xtick.major.width": 0.5,
            "ytick.major.width": 0.5,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "savefig.transparent": False,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "text.color": TEXT,
            "axes.labelcolor": TEXT,
            "xtick.color": TEXT,
            "ytick.color": TEXT,
        }
    )


def read_sources() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    registry = pd.read_csv(
        INPUT / "Figure5B_56_neuronal_units_source_data_v1_2_2.tsv", sep="\t"
    )
    rankings = pd.read_csv(
        SERVER / "neuronal_identity_marker_full_rankings.tsv.gz",
        sep="\t",
        low_memory=False,
    )
    display = pd.read_csv(
        SERVER / "neuronal_identity_display_markers.tsv", sep="\t"
    )
    dot = pd.read_csv(
        SERVER / "neuronal_identity_marker_dotplot_source.tsv.gz",
        sep="\t",
        low_memory=False,
    )
    go = pd.read_csv(
        SERVER / "neuronal_identity_marker_GO_BP_enrichment.tsv.gz",
        sep="\t",
        low_memory=False,
    )
    if registry.shape[0] != 56 or registry["selected12"].astype(bool).sum() != 12:
        raise RuntimeError("The frozen 56-state/12-priority registry failed validation")
    if display["mast_unit_id"].nunique() != 12:
        raise RuntimeError("Display markers do not cover all 12 priority states")
    return registry, rankings, display, dot, go


def add_panel_letter(fig: mpl.figure.Figure, x: float, y: float, letter: str) -> None:
    fig.text(x, y, letter, ha="left", va="top", fontsize=13, fontweight="bold")


def short_label(label: str, width: int = 28) -> str:
    if len(label) <= width:
        return label
    return textwrap.shorten(label, width=width, placeholder="...")


def marker_size(pct: np.ndarray | float) -> np.ndarray | float:
    return 4.5 + 39.0 * np.asarray(pct)


def marker_region_axis(
    ax: mpl.axes.Axes,
    region: str,
    registry: pd.DataFrame,
    display: pd.DataFrame,
    dot: pd.DataFrame,
    compact: bool,
) -> None:
    reg = registry.loc[registry["tissue_or_region"].eq(region)].copy()
    reg = reg.sort_values(["display_order", "publication_abbreviation"])
    states = reg["publication_abbreviation"].tolist()
    labels = dict(zip(reg["publication_abbreviation"], reg["analysis_label_v1_2_1"]))
    selected = reg.loc[reg["selected12"].astype(bool), "publication_abbreviation"].tolist()

    markers = display.loc[display["tissue_or_region"].eq(region)].copy()
    markers = markers.sort_values(["publication_abbreviation", "display_rank", "gene"])
    marker_rows = markers[["gene", "publication_abbreviation", "display_rank"]].drop_duplicates()
    genes = marker_rows["gene"].tolist()
    owners = marker_rows["publication_abbreviation"].tolist()

    dot_region = dot.loc[dot["tissue_or_region"].eq(region)].copy()
    dot_region = dot_region.drop_duplicates(["publication_abbreviation", "gene"])
    chunks = []
    for marker_x, marker in marker_rows.reset_index(drop=True).iterrows():
        chunk = dot_region.loc[
            dot_region["publication_abbreviation"].isin(states)
            & dot_region["gene"].eq(marker["gene"])
        ].copy()
        chunk["marker_x"] = marker_x
        chunk["marker_owner_for_column"] = marker["publication_abbreviation"]
        chunks.append(chunk)
    z = pd.concat(chunks, ignore_index=True)
    y_map = {s: len(states) - 1 - i for i, s in enumerate(states)}

    for state in selected:
        yy = y_map[state]
        ax.axhspan(yy - 0.47, yy + 0.47, color=REGION_COLORS[region], alpha=0.10, zorder=0)

    for xx in range(len(genes)):
        ax.axvline(xx, color=GRID, lw=0.36, zorder=0)
    for yy in range(len(states)):
        ax.axhline(yy, color="#EFEFEF", lw=0.30, zorder=0)

    x = z["marker_x"].to_numpy()
    y = z["publication_abbreviation"].map(y_map).to_numpy()
    is_owner = z["marker_owner_for_column"].eq(z["publication_abbreviation"]).to_numpy()
    ax.scatter(
        x,
        y,
        s=marker_size(z["pct_expressed"].to_numpy()),
        c=z["scaled_mean_within_gene_region"].clip(-1.5, 2.5),
        cmap=MARKER_CMAP,
        norm=Normalize(-1.5, 2.5),
        edgecolors=np.where(is_owner, TEXT, "#A8A8A8"),
        linewidths=np.where(is_owner, 0.80, 0.28),
        zorder=3,
    )

    for i, (gene, owner) in enumerate(zip(genes, owners)):
        ax.add_patch(
            Rectangle(
                (i - 0.47, len(states) - 0.10),
                0.94,
                0.20,
                color=REGION_COLORS[region],
                alpha=0.85 if owner == selected[0] else 0.42,
                clip_on=False,
                linewidth=0,
            )
        )

    ax.set_xlim(-0.55, len(genes) - 0.45)
    ax.set_ylim(-0.55, len(states) - 0.35)
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, rotation=52, ha="right", va="top", fontsize=5.0 if compact else 5.3)
    ax.set_yticks(range(len(states)))
    y_labels = list(reversed(states))
    ax.set_yticklabels(y_labels, fontsize=4.8 if compact else 5.2)
    for tick in ax.get_yticklabels():
        if tick.get_text() in selected:
            tick.set_fontweight("bold")
            tick.set_color(REGION_COLORS[region])

    target_text = "  |  ".join(
        f"{state.split('-')[-1]} {short_label(labels[state], 24)}" for state in selected
    )
    ax.set_title(
        f"{REGION_LABEL[region]}  |  {len(states)} states\n{target_text}",
        loc="left",
        color=TEXT,
        fontsize=6.2 if compact else 6.6,
        fontweight="bold",
        pad=5.0,
        linespacing=1.35,
    )
    ax.tick_params(length=0, pad=1.4)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_color("#B8B8B8")
    ax.spines["bottom"].set_color("#B8B8B8")


def draw_marker_panel(
    fig: mpl.figure.Figure,
    spec,
    registry: pd.DataFrame,
    display: pd.DataFrame,
    dot: pd.DataFrame,
    compact: bool,
    with_letter: bool,
) -> None:
    inner = GridSpecFromSubplotSpec(
        2,
        1,
        subplot_spec=spec,
        height_ratios=[0.095, 1],
        hspace=0.16,
    )
    title_ax = fig.add_subplot(inner[0])
    title_ax.axis("off")
    title_ax.text(
        0.0,
        0.94,
        "Condition-stable markers distinguish priority neuronal states",
        fontsize=8.5 if compact else 9.0,
        fontweight="bold",
        ha="left",
        va="top",
    )
    title_ax.text(
        0.0,
        0.02,
        "Target versus same-class regional neurons (CB-N01: all neurons); all regional states shown. Stable in both conditions and >=5/6 animals; technical, IEG and microbiota-DE genes excluded.",
        fontsize=5.15,
        color=MUTED,
        ha="left",
        va="bottom",
    )
    if with_letter:
        title_ax.text(-0.055, 1.06, "A", transform=title_ax.transAxes, fontsize=13, fontweight="bold", va="top")

    body = GridSpecFromSubplotSpec(
        3,
        2,
        subplot_spec=inner[1],
        hspace=0.66 if compact else 0.62,
        wspace=0.48,
    )
    axes = []
    for idx, region in enumerate(REGION_ORDER):
        ax = fig.add_subplot(body[idx // 2, idx % 2])
        marker_region_axis(ax, region, registry, display, dot, compact=compact)
        axes.append(ax)

    legend_ax = axes[-1]
    size_handles = [
        Line2D(
            [],
            [],
            marker="o",
            linestyle="",
            markersize=math.sqrt(marker_size(p)) * 0.55,
            markerfacecolor="#88B9AD",
            markeredgecolor="#777777",
            markeredgewidth=0.35,
            label=f"{int(p * 100)}%",
        )
        for p in (0.25, 0.50, 0.75)
    ]
    legend_ax.legend(
        handles=size_handles,
        title="Nuclei expressing",
        ncol=3,
        frameon=False,
        fontsize=4.8,
        title_fontsize=5.0,
        handletextpad=0.2,
        columnspacing=0.6,
        bbox_to_anchor=(1.02, -0.37),
        loc="upper right",
    )
    cax = legend_ax.inset_axes([0.02, -0.32, 0.40, 0.055])
    cb = mpl.colorbar.ColorbarBase(cax, cmap=MARKER_CMAP, norm=Normalize(-1.5, 2.5), orientation="horizontal")
    cb.set_ticks([-1.5, 0, 2.5])
    cb.ax.tick_params(labelsize=4.7, length=1.5, pad=1)
    cb.outline.set_linewidth(0.35)
    cb.set_label("Mean expression (z score within region and gene)", fontsize=4.8, labelpad=1.5)


GO_THEME_RULES = [
    ("cAMP signalling", re.compile(r"\bcamp\b", re.IGNORECASE)),
    ("Neuropeptide / GPCR signalling", re.compile(r"neuropeptide|g protein-coupled receptor", re.IGNORECASE)),
    ("Membrane excitability", re.compile(r"membrane potential|action potential", re.IGNORECASE)),
    ("Ion / calcium transport", re.compile(r"ion transport|transmembrane transport|calcium ion", re.IGNORECASE)),
    ("Synapse assembly / organization", re.compile(r"synapse assembly|synapse organization|synapse structure|synaptic membrane adhesion", re.IGNORECASE)),
    ("Synaptic signalling", re.compile(r"synaptic signaling|synaptic transmission|trans-synaptic", re.IGNORECASE)),
    ("Axon / neurite patterning", re.compile(r"axon|dendrit|neuron projection|neurite", re.IGNORECASE)),
    ("Cell adhesion / junctions", re.compile(r"cell-cell adhesion|cell junction", re.IGNORECASE)),
    ("Neural differentiation / regional identity", re.compile(r"neuron differentiation|neural|nervous system|forebrain|telencephalon|hippocampus development|brain development", re.IGNORECASE)),
    ("Learning / memory / behaviour", re.compile(r"learning|memory|cognition|behavio", re.IGNORECASE)),
    ("ECM / proteoglycan", re.compile(r"extracellular matrix|proteoglycan", re.IGNORECASE)),
]


def ratio_to_float(value: str | float) -> float:
    if isinstance(value, (float, int, np.floating)):
        return float(value)
    left, right = str(value).split("/")
    return float(left) / float(right)


def select_go_themes(go: pd.DataFrame, state_order: list[str]) -> tuple[pd.DataFrame, list[str]]:
    z = go.copy()
    z["p.adjust"] = pd.to_numeric(z["p.adjust"], errors="coerce")
    z = z[z["p.adjust"].lt(0.05) & z["Description"].notna()].copy()
    z["gene_ratio"] = z["GeneRatio"].map(ratio_to_float)
    z["neglog10_fdr"] = -np.log10(z["p.adjust"].clip(lower=1e-300))
    def assign_theme(term: str) -> str | None:
        for theme, pattern in GO_THEME_RULES:
            if pattern.search(str(term)):
                return theme
        return None

    z["functional_theme"] = z["Description"].map(assign_theme)
    z = z[z["functional_theme"].notna()].copy()
    z["state_order"] = pd.Categorical(z["publication_abbreviation"], state_order, ordered=True)
    display = (
        z.sort_values(
            ["state_order", "functional_theme", "p.adjust", "gene_ratio", "Description"],
            ascending=[True, True, True, False, True],
        )
        .groupby(["publication_abbreviation", "functional_theme"], observed=True, as_index=False)
        .first()
    )
    theme_order = [theme for theme, _ in GO_THEME_RULES]
    themes = [theme for theme in theme_order if theme in set(display["functional_theme"])]
    return display, themes


def draw_go_panel(
    fig: mpl.figure.Figure,
    spec,
    registry: pd.DataFrame,
    go: pd.DataFrame,
    with_letter: bool,
    title_x: float = 0.0,
) -> pd.DataFrame:
    state_table = registry.loc[registry["selected12"].astype(bool)].copy()
    state_table["region_rank"] = state_table["tissue_or_region"].map({r: i for i, r in enumerate(REGION_ORDER)})
    state_table = state_table.sort_values(["region_rank", "display_order"])
    states = state_table["publication_abbreviation"].tolist()
    plot_data, themes = select_go_themes(go, states)
    if not themes:
        raise RuntimeError("No GO biological-process term passed BH FDR < 0.05")

    inner = GridSpecFromSubplotSpec(2, 1, subplot_spec=spec, height_ratios=[0.16, 1], hspace=0.08)
    title_ax = fig.add_subplot(inner[0])
    title_ax.axis("off")
    title_ax.text(
        title_x,
        0.94,
        "Stable marker sets define baseline identity programmes",
        fontsize=8.5,
        fontweight="bold",
        ha="left",
        va="top",
    )
    title_ax.text(
        title_x,
        0.02,
        "Best BH-significant GO term per prespecified identity theme; same-class regional background. CB-N01: all neurons; HY-N02: none at FDR < 0.05.",
        fontsize=5.15,
        color=MUTED,
        ha="left",
        va="bottom",
    )
    if with_letter:
        title_ax.text(title_x - 0.055, 1.06, "B", transform=title_ax.transAxes, fontsize=13, fontweight="bold", va="top")

    ax = fig.add_subplot(inner[1])
    x_map = {state: i for i, state in enumerate(states)}
    y_map = {theme: len(themes) - 1 - i for i, theme in enumerate(themes)}
    plot_data = plot_data[plot_data["publication_abbreviation"].isin(states)].copy()
    x = plot_data["publication_abbreviation"].map(x_map).to_numpy()
    y = plot_data["functional_theme"].map(y_map).to_numpy()
    ratio = plot_data["gene_ratio"].clip(0, 0.60).to_numpy()
    sig = plot_data["neglog10_fdr"].clip(0, 20).to_numpy()

    for xx in range(len(states)):
        ax.axvline(xx, color="#ECEFF1", lw=0.40, zorder=0)
    for yy in range(len(themes)):
        ax.axhline(yy, color="#F0F0F0", lw=0.35, zorder=0)
    ax.scatter(
        x,
        y,
        s=7 + ratio * 145,
        c=sig,
        cmap=GO_CMAP,
        norm=Normalize(1.3, max(4.0, min(20.0, float(np.nanmax(sig))))),
        edgecolors="#4D4D4D",
        linewidths=0.30,
        zorder=3,
    )

    for i, row in state_table.reset_index(drop=True).iterrows():
        ax.add_patch(
            Rectangle(
                (i - 0.48, len(themes) - 0.04),
                0.96,
                0.23,
                color=REGION_COLORS[row["tissue_or_region"]],
                clip_on=False,
                linewidth=0,
            )
        )
    for i in range(1, len(states)):
        if state_table.iloc[i]["tissue_or_region"] != state_table.iloc[i - 1]["tissue_or_region"]:
            ax.axvline(i - 0.5, color="#A0A0A0", lw=0.65, zorder=1)

    ax.set_xlim(-0.55, len(states) - 0.45)
    ax.set_ylim(-0.55, len(themes) - 0.30)
    ax.set_xticks(range(len(states)))
    ax.set_xticklabels(states, rotation=52, ha="right", fontsize=5.1)
    ax.set_yticks(range(len(themes)))
    ax.set_yticklabels(list(reversed(themes)), fontsize=5.0)
    ax.tick_params(length=0, pad=1.6)
    ax.set_xlabel("Priority neuronal state", labelpad=3)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_color("#B8B8B8")
    ax.spines["bottom"].set_color("#B8B8B8")

    ratio_handles = [
        Line2D(
            [], [], marker="o", linestyle="", markersize=math.sqrt(7 + value * 145) * 0.55,
            markerfacecolor="#86AFC9", markeredgecolor="#4D4D4D", markeredgewidth=0.3,
            label=f"{value:.2f}"
        )
        for value in (0.10, 0.25, 0.40)
    ]
    ax.legend(
        handles=ratio_handles,
        title="Gene ratio",
        ncol=3,
        frameon=False,
        fontsize=4.8,
        title_fontsize=5.0,
        loc="upper left",
        bbox_to_anchor=(0.0, -0.25),
        handletextpad=0.2,
        columnspacing=0.7,
    )
    cax = ax.inset_axes([0.69, -0.22, 0.27, 0.045])
    norm = Normalize(1.3, max(4.0, min(20.0, float(np.nanmax(sig)))))
    cb = mpl.colorbar.ColorbarBase(cax, cmap=GO_CMAP, norm=norm, orientation="horizontal")
    cb.ax.tick_params(labelsize=4.7, length=1.5, pad=1)
    cb.outline.set_linewidth(0.35)
    cb.set_label("-log10(BH FDR)", fontsize=4.8, labelpad=1.5)
    return plot_data


def save_figure(fig: mpl.figure.Figure, stem: str) -> None:
    PDF.mkdir(parents=True, exist_ok=True)
    fig.savefig(PDF / f"{stem}.pdf", bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def main() -> None:
    configure_style()
    SOURCE.mkdir(parents=True, exist_ok=True)
    registry, rankings, display, dot, go = read_sources()

    # Standalone marker-validation panel.
    fig = plt.figure(figsize=(7.2, 8.3))
    gs = GridSpec(1, 1, figure=fig, left=0.115, right=0.985, top=0.985, bottom=0.065)
    draw_marker_panel(fig, gs[0], registry, display, dot, compact=False, with_letter=False)
    save_figure(fig, "ExtendedData_Figure5_1B_priority_state_marker_dotplot")

    # Standalone function panel.
    fig = plt.figure(figsize=(7.2, 6.2))
    gs = GridSpec(1, 1, figure=fig, left=0.30, right=0.985, top=0.975, bottom=0.16)
    go_plot_data = draw_go_panel(fig, gs[0], registry, go, with_letter=False)
    save_figure(fig, "ExtendedData_Figure5_1C_marker_identity_GO")

    selected_rankings = rankings[rankings["mast_unit_id"].isin(display["mast_unit_id"].unique())].copy()
    selected_rankings.to_csv(SOURCE / "neuronal_identity_marker_full_rankings.tsv.gz", sep="\t", index=False, compression="gzip")
    display.to_csv(SOURCE / "neuronal_identity_display_markers.tsv", sep="\t", index=False)
    dot.to_csv(SOURCE / "neuronal_identity_marker_dotplot_source.tsv.gz", sep="\t", index=False, compression="gzip")
    go_plot_data.to_csv(SOURCE / "neuronal_identity_GO_display_source.tsv", sep="\t", index=False)
    go.to_csv(SOURCE / "neuronal_identity_GO_complete_source.tsv.gz", sep="\t", index=False, compression="gzip")


if __name__ == "__main__":
    main()
