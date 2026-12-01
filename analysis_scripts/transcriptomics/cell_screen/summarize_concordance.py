"""Summarize MAST and animal pseudobulk effects over the shared tested genes in each context."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def summarize(shared_table, output):
    columns = ["mast_unit_id", "gene", "analysis_arm", "MAST_effect_SPF_minus_GF",
               "PB_log2FC_SPF_minus_GF", "mast_p_value", "pseudobulk_p_value"]
    genes = pd.read_csv(shared_table, sep="\t", usecols=columns)
    if genes[["mast_unit_id", "gene"]].duplicated().any():
        raise ValueError("Multiple rows for the same gene and context.")
    if genes.groupby("mast_unit_id").analysis_arm.nunique().ne(1).any():
        raise ValueError("Each context must belong to one analysis arm.")
    rows = []
    for (arm, context), group in genes.groupby(["analysis_arm", "mast_unit_id"]):
        valid = np.isfinite(group[columns[3:]]).all(axis=1)
        mast = group.loc[valid, "MAST_effect_SPF_minus_GF"]
        bulk = group.loc[valid, "PB_log2FC_SPF_minus_GF"]
        nonzero = mast.ne(0) & bulk.ne(0)
        same = (nonzero & np.sign(mast).eq(np.sign(bulk))).sum()
        rows.append(dict(mast_unit_id=context, analysis_arm=arm,
                         common_valid_tested_genes=len(mast),
                         nonzero_comparable_genes=nonzero.sum(), same_direction_genes=same,
                         opposite_direction_genes=nonzero.sum()-same,
                         direction_agreement=same/nonzero.sum() if nonzero.any() else np.nan,
                         spearman_rho=mast.rank().corr(bulk.rank())))
    contexts = pd.DataFrame(rows)
    arms = contexts.groupby("analysis_arm").agg(
        contexts=("mast_unit_id", "size"),
        shared_gene_context_pairs=("common_valid_tested_genes", "sum"),
        median_within_context_Spearman=("spearman_rho", "median"),
        median_same_direction_fraction=("direction_agreement", "median"))
    output.mkdir(parents=True, exist_ok=True)
    contexts.to_csv(output / "context_concordance.tsv", index=False, sep="\t")
    arms.to_csv(output / "arm_concordance.tsv", sep="\t")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shared_table", type=Path, help="Final gene-by-context table with paired MAST and pseudobulk estimates.")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    summarize(args.shared_table, args.output)
