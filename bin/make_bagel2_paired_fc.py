#!/usr/bin/env python

# ---------------------------------
# BAGEL:  Bayesian Analysis of Gene EssentaLity
# (c) Traver Hart <traver@hart-lab.org>, Eiru Kim <rooeikim@gmail.com> 2017.

# Acknowledgements: John McGonigle <j.e.mcgonigle@gmail.com>
# modified 10/2019
# Free to modify and redistribute with attribution
# ---------------------------------

# ------------------------------------
# constants

"""
MIT License

Copyright (c) 2020 Hart Lab

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""

#!/usr/bin/env python3

import argparse
import pandas as pd
import numpy as np


def detect_sgrna_col(df: pd.DataFrame) -> str:
    for col in ["sgRNA", "REAGENT_ID", "sgrna", "guide", "Guide"]:
        if col in df.columns:
            return col
    raise ValueError("Could not find sgRNA column.")


def detect_gene_col(df: pd.DataFrame) -> str | None:
    for col in ["Gene", "GENE", "gene", "Hugo_Symbol"]:
        if col in df.columns:
            return col
    return None


def extract_gene_from_sgrna(series: pd.Series) -> pd.Series:
    genes = series.astype(str).str.replace(r"^sg", "", regex=True)
    genes = genes.str.replace(r"_[0-9]+$", "", regex=True)
    return genes


def main():
    parser = argparse.ArgumentParser(
        description="Create BAGEL2-style paired normalized readcount and foldchange files."
    )
    parser.add_argument("--count-table", required=True, help="Input count table from crisprseq / MAGeCK count")
    parser.add_argument("--pairs", required=True, help="TSV with columns: control, treatment, label")
    parser.add_argument("--out-foldchange", required=True, help="Output paired foldchange file")
    parser.add_argument("--out-normed-readcount", required=True, help="Output normalized readcount file")
    parser.add_argument(
        "--pseudocount",
        type=float,
        default=1.0,
        help="Pseudocount added before normalization (default: 1.0)"
    )
    parser.add_argument(
        "--min-reads",
        type=float,
        default=0.0,
        help="Filter guides using normalized control counts >= min_reads. "
             "Default 0.0 to preserve all guides unless you want BAGEL-like filtering."
    )
    args = parser.parse_args()

    df = pd.read_csv(args.count_table, sep=None, engine="python")
    pairs = pd.read_csv(args.pairs, sep="\t")

    required_pair_cols = {"control", "treatment", "label"}
    if not required_pair_cols.issubset(pairs.columns):
        raise ValueError("Pair file must contain columns: control, treatment, label")

    sgrna_col = detect_sgrna_col(df)
    gene_col = detect_gene_col(df)

    # Determine gene column
    if gene_col is None:
        gene_series = extract_gene_from_sgrna(df[sgrna_col])
    else:
        gene_series = df[gene_col].astype(str)

    # Validate sample columns
    sample_cols = []
    missing = []
    for _, row in pairs.iterrows():
        control = row["control"]
        treatment = row["treatment"]
        if control not in df.columns:
            missing.append(control)
        if treatment not in df.columns:
            missing.append(treatment)
        sample_cols.extend([control, treatment])

    if missing:
        raise ValueError(f"Samples missing from count table: {sorted(set(missing))}")

    # Keep unique sample order as they appear in the pair file
    seen = set()
    ordered_sample_cols = []
    for col in sample_cols:
        if col not in seen:
            ordered_sample_cols.append(col)
            seen.add(col)

    counts = df[ordered_sample_cols].astype(float).copy()

    # BAGEL-style pseudocount + per-column normalization to 10,000,000 reads
    counts_pc = counts + args.pseudocount
    col_sums = counts_pc.sum(axis=0)

    if (col_sums <= 0).any():
        bad = col_sums[col_sums <= 0].index.tolist()
        raise ValueError(f"These columns have non-positive total counts after pseudocount: {bad}")

    normed = counts_pc.div(col_sums, axis=1) * 10_000_000

    # Optional filtering based on paired control columns.
    # BAGEL's original fc filters on the control column readcount threshold. Here we keep
    # a guide if ANY paired control passes the threshold, which is a reasonable extension
    # for paired replicates.
    if args.min_reads > 0:
        control_cols = pairs["control"].tolist()
        keep_mask = (normed[control_cols] >= args.min_reads).any(axis=1)
        normed = normed.loc[keep_mask].copy()
        reagent_ids = df.loc[keep_mask, sgrna_col].reset_index(drop=True)
        genes = gene_series.loc[keep_mask].reset_index(drop=True)
    else:
        reagent_ids = df[sgrna_col].reset_index(drop=True)
        genes = gene_series.reset_index(drop=True)
        normed = normed.reset_index(drop=True)

    # Write normalized readcount
    normed_out = pd.DataFrame()
    normed_out["sgRNA"] = reagent_ids
    normed_out["Gene"] = genes
    for col in ordered_sample_cols:
        normed_out[col] = normed[col].values

    normed_out.to_csv(
        args.out_normed_readcount,
        sep="\t",
        index=False,
        float_format="%.2f"
    )

    # Compute paired fold changes from normalized counts
    fc_out = pd.DataFrame()
    fc_out["REAGENT_ID"] = reagent_ids
    fc_out["GENE"] = genes

    for _, row in pairs.iterrows():
        control = row["control"]
        treatment = row["treatment"]
        label = row["label"]

        fc_out[label] = np.log2(normed[treatment].values / normed[control].values)

    fc_out.to_csv(
        args.out_foldchange,
        sep="\t",
        index=False,
        float_format="%.6f"
    )


if __name__ == "__main__":
    main()