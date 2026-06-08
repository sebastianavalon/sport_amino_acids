#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Purpose: Compute amino-acid group summaries.
# Usage: see README.md.


# This script processes the plasma and urine amino acid data, creating functional groups, calculating deltas and AUC, and performing Kruskal-Wallis tests with BH correction.
# Usage:
#   python grupowanie.py --plasma path/to/plasma.tsv --urine path/to/urine.tsv --outdir path/to/output_directory
# The output directory will contain per-participant delta and AUC files, as well as a statistics file with p-values and q-values for each metric.
# Make sure to have the required libraries installed (numpy, pandas, scipy) and adjust the SUPP_MAP and WEEK_MAP if your sample codes differ from the expected format.
# Author: Sebastian P. (SebastianAvalon)

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import kruskal


# ----------------------------
# BH correction
# ----------------------------
def bh_fdr(pvals):
    p = np.array(pvals, dtype=float)
    q = np.full_like(p, np.nan)

    idx = np.where(~np.isnan(p))[0]
    if idx.size == 0:
        return q

    p_non = p[idx]
    order = np.argsort(p_non)
    p_sorted = p_non[order]

    m = len(p_sorted)
    ranks = np.arange(1, m + 1)
    q_sorted = p_sorted * m / ranks
    q_sorted = np.minimum.accumulate(q_sorted[::-1])[::-1]
    q_sorted = np.clip(q_sorted, 0, 1)

    q_non = np.empty_like(p_sorted)
    q_non[order] = q_sorted
    q[idx] = q_non
    return q


# ----------------------------
# Kruskal-Wallis
# ----------------------------
def kw_test(values, groups):
    d = pd.DataFrame({"v": values, "g": groups}).dropna()
    if d["g"].nunique() < 2:
        return np.nan
    grouped = [x["v"].values for _, x in d.groupby("g")]
    try:
        return float(kruskal(*grouped)[1])
    except Exception:
        return np.nan


# ----------------------------
# Functional groups
# ----------------------------
def create_groups(df, aa_cols):
    groups = {
        "BCAA": ["Leucine", "Isoleucine", "Valine"],
        "AAA": ["Phenylalanine", "Tyrosine", "Tryptophan"],
        "UreaCycle": ["Arginine", "Ornithine", "Citrulline"],
        "Sulfur": ["Methionine", "Taurine"],
        "GlutamateFamily": ["Glutamic acid", "Glutamine", "Aspartic acid"],
    }

    # only keep columns that exist
    for g in list(groups.keys()):
        cols = [c for c in groups[g] if c in aa_cols]
        groups[g] = cols
        if cols:
            df[g] = df[cols].sum(axis=1)

    # total AA across all measured amino acids (original AA columns only)
    df["TotalAA"] = df[aa_cols].sum(axis=1)

    return df


# ----------------------------
# Parse sample code
# ----------------------------
SUPP_MAP = {1: "WPC", 2: "RPI", 3: "PPI", 4: "MIX"}
WEEK_MAP = {0: 0, 1: 4, 2: 8}


def parse_sample_code(code):
    parts = str(code).strip().split("_")
    if len(parts) != 4:
        return (np.nan, np.nan, np.nan, np.nan)
    try:
        A = int(parts[0])
        B = int(parts[1])
        CC = int(parts[2])
        D = int(parts[3])
        return (A, B, CC, D)
    except Exception:
        return (np.nan, np.nan, np.nan, np.nan)


# ----------------------------
# Main processing
# ----------------------------
def process_file(filepath: Path, outdir: Path):
    df = pd.read_csv(filepath, sep="\t")
    df.columns = df.columns.str.strip()

    if "Kod probki" not in df.columns:
        raise ValueError("Column 'Kod probki' not found in file (must be first column you added).")

    # derive participant/supplement/week from code
    parsed = df["Kod probki"].apply(parse_sample_code)
    df[["block_A", "group_B", "pid_CC", "tp_D"]] = pd.DataFrame(parsed.tolist(), index=df.index)

    df["participant"] = df["pid_CC"].apply(
        lambda x: f"participant_{int(x):02d}" if pd.notna(x) else np.nan
    )
    df["supplement"] = df["group_B"].map(SUPP_MAP)
    df["week"] = df["tp_D"].map(WEEK_MAP)

    # safety checks for mapping
    if df["participant"].isna().any():
        bad = df[df["participant"].isna()]["Kod probki"].head(10).tolist()
        raise ValueError(f"Could not parse participant from some codes. Examples: {bad}")

    if df["supplement"].isna().any():
        bad = df[df["supplement"].isna()][["Kod probki", "group_B"]].head(10).to_string(index=False)
        raise ValueError(
            "Some supplement groups could not be mapped (check SUPP_MAP). Examples:\n" + bad
        )

    if df["week"].isna().any():
        bad = df[df["week"].isna()][["Kod probki", "tp_D"]].head(10).to_string(index=False)
        raise ValueError(
            "Some timepoints could not be mapped (check WEEK_MAP). Examples:\n" + bad
        )

    # amino acid columns = everything except these technical columns
    tech_cols = {"Kod probki", "block_A", "group_B", "pid_CC", "tp_D", "participant", "supplement", "week"}
    aa_cols = [c for c in df.columns if c not in tech_cols]

    # convert AA to numeric (commas to dots if needed)
    for c in aa_cols:
        if df[c].dtype == object:
            df[c] = df[c].astype(str).str.replace(",", ".", regex=False)
        df[c] = pd.to_numeric(df[c], errors="coerce")

    # validation: duplicates participant-week
    if df.duplicated(subset=["participant", "week"], keep=False).any():
        dups = df[df.duplicated(subset=["participant", "week"], keep=False)][
            ["participant", "week", "Kod probki", "supplement"]
        ].sort_values(["participant", "week"])
        sample = dups.head(20).to_string(index=False)
        raise ValueError(
            "Duplicate rows for the same (participant, week) detected. First duplicates:\n" + sample
        )

    # create functional groups on raw data
    df = create_groups(df, aa_cols)

    metric_cols = aa_cols + ["BCAA", "AAA", "UreaCycle", "Sulfur", "GlutamateFamily", "TotalAA"]
    metric_cols = [c for c in metric_cols if c in df.columns]

    # pivot
    pivot = df.pivot_table(
        index=["participant", "supplement"],
        columns="week",
        values=metric_cols,
        aggfunc="mean",
    )

    def get_week(w):
        if w in pivot.columns.levels[1]:
            return pivot.xs(w, level=1, axis=1)
        return pd.DataFrame(np.nan, index=pivot.index, columns=metric_cols)

    W0 = get_week(0)
    W4 = get_week(4)
    W8 = get_week(8)

    delta4 = W4 - W0
    delta8 = W8 - W0

    auc = ((W0 + W4) / 2) * 4 + ((W4 + W8) / 2) * 4
    # AUC only for complete cases per cell
    auc = auc.where(W0.notna() & W4.notna() & W8.notna())

    # write per-participant outputs
    delta4.reset_index().to_csv(outdir / f"{filepath.stem}_delta4.tsv", sep="\t", index=False, float_format="%.6f")
    delta8.reset_index().to_csv(outdir / f"{filepath.stem}_delta8.tsv", sep="\t", index=False, float_format="%.6f")
    auc.reset_index().to_csv(outdir / f"{filepath.stem}_auc.tsv", sep="\t", index=False, float_format="%.6f")

    # statistics
    grp = delta4.reset_index()["supplement"]
    d4_vals = delta4.reset_index(drop=True)
    d8_vals = delta8.reset_index(drop=True)
    auc_vals = auc.reset_index(drop=True)

    rows = []
    for m in metric_cols:
        p_d4 = kw_test(d4_vals[m], grp)
        p_d8 = kw_test(d8_vals[m], grp)
        p_auc = kw_test(auc_vals[m], grp)
        rows.append([m, p_d4, p_d8, p_auc])

    res = pd.DataFrame(rows, columns=["metric", "p_delta4", "p_delta8", "p_auc"])
    res["q_delta4"] = bh_fdr(res["p_delta4"].values)
    res["q_delta8"] = bh_fdr(res["p_delta8"].values)
    res["q_auc"] = bh_fdr(res["p_auc"].values)

    res.sort_values(["q_auc", "q_delta8", "q_delta4"], inplace=True, na_position="last")
    res.to_csv(outdir / f"{filepath.stem}_statistics.tsv", sep="\t", index=False, float_format="%.6g")


# ----------------------------
# ENTRY POINT
# ----------------------------
if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--plasma", required=True)
    parser.add_argument("--urine", required=True)
    parser.add_argument("--outdir", default="AA_results")
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(exist_ok=True)

    process_file(Path(args.plasma), outdir)
    process_file(Path(args.urine), outdir)

    print("Pipeline finished successfully.")
