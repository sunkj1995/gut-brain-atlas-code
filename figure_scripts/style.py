"""Frozen display ordering and colours used by the current Figure 3."""
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
GF = "#0072B2"

SPF = "#D55E00"

TEXT = "#202124"

GRID = "#E6E8EA"

EFFECT_CMAP = LinearSegmentedColormap.from_list(
    "gf_to_spf",
    [(0.0, GF), (0.48, "#F7F7F7"), (0.52, "#F7F7F7"), (1.0, SPF)],
)

STAGE_ORDER = ["OPC", "COP", "NFOL", "MFOL", "MOL"]

STAGE_COLORS = {
    "OPC": "#248F82",
    "COP": "#66B59F",
    "NFOL": "#E1BF61",
    "MFOL": "#E68B4F",
    "MOL": "#6B58A5",
}

REGION_ORDER = [
    "brainstem",
    "cerebellum",
    "hippocampus",
    "hypothalamus",
    "prefrontal_cortex",
    "striatum",
]

REGION_ABBR = {
    "brainstem": "BS",
    "cerebellum": "CB",
    "hippocampus": "HC",
    "hypothalamus": "HY",
    "prefrontal_cortex": "PFC",
    "striatum": "STR",
}

REGION_COLORS = {
    "brainstem": "#4C78A8",
    "cerebellum": "#F58518",
    "hippocampus": "#54A24B",
    "hypothalamus": "#E45756",
    "prefrontal_cortex": "#B279A2",
    "striatum": "#FF9DA6",
}

PATH_ORDER = [
    "TNF/NF-kB immediate-early",
    "Cell adhesion / myelin interface",
    "Cytoskeletal / microtubule",
    "Cholesterol biosynthesis",
    "Glial differentiation",
    "Oxidative phosphorylation",
    "mTORC1-associated proteostasis",
    "MYC-associated biosynthesis",
    "Protein-folding / chaperone programme",
    "Redox-defence programme",
]

LEADING_GENE_GROUPS = {
    "TNF/NF-kB immediate-early": ["Fosb", "Kdm6b"],
    "Cell adhesion / myelin interface": ["Gnai2", "Cldn11"],
    "Cytoskeletal / microtubule": ["Bin1", "Kif1b"],
    "Cholesterol biosynthesis": ["Hmgcs1", "Dhcr24"],
    "Glial differentiation": ["Cnp", "Sox10"],
    "Oxidative phosphorylation": ["Cox7a2", "Ndufa4"],
    "mTORC1-associated proteostasis": ["Hsp90b1", "Hspa5"],
    "MYC-associated biosynthesis": ["Psma2", "Hspe1"],
    "Protein-folding / chaperone programme": ["Ppia", "Cryab"],
    "Redox-defence programme": ["Prdx1", "Gpx4"],
}

LEADING_GENE_ORDER = [gene for genes in LEADING_GENE_GROUPS.values() for gene in genes]

def bool_series(series: pd.Series) -> pd.Series:
    if series.dtype == bool:
        return series
    return series.astype(str).str.lower().isin(["true", "t", "1", "yes"])

def ordered_units(data: pd.DataFrame) -> pd.DataFrame:
    units = (
        data[["mast_unit_id", "column_index", "unit_short", "assay_modality", "tissue_or_region", "analysis_label_v1_2_1"]]
        .drop_duplicates()
        .sort_values("column_index")
        .reset_index(drop=True)
    )
    if units["column_index"].tolist() != list(range(24)):
        raise ValueError("Unexpected analysis-unit order")
    units['unit_short'] = units['unit_short'].str.replace('HC-','HIP-',regex=False).str.replace('HY-','HYP-',regex=False)
    return units
REGION_ABBR.update(hippocampus="HIP",hypothalamus="HYP")
REGION_COLORS.update(prefrontal_cortex="#3B5BA9",hippocampus="#7A5195",striatum="#0087A8",hypothalamus="#D95F5F",brainstem="#4D908E",cerebellum="#F28E2B")
