#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Purpose: Compute delta and AUC summaries for amino-acid time courses.
# Usage: see README.md.


import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kruskal


def bh_fdr(pvals: pd.Series) -> pd.Series:
    """Benjamini–Hochberg FDR adjustment."""
    p = pvals.astype(float).to_numpy()
    q = np.full_like(p, np.nan, dtype=float)

    idx = np.where(~np.isnan(p))[0]
    if idx.size == 0:
        return pd.Series(q, index=pvals.index)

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
    return pd.Series(q, index=pvals.index)


def compute_auc_trapz(w0, w4, w8, dt1=4.0, dt2=4.0):
    """AUC(0-8) trapezoids for 0-4-8."""
    return ((w0 + w4) / 2.0) * dt1 + ((w4 + w8) / 2.0) * dt2


def kruskal_by_group(values: pd.Series, groups: pd.Series):
    """Return p-value of Kruskal–Wallis across groups, or NaN if not computable."""
    df = pd.DataFrame({"v": values, "g": groups}).dropna()
    if df.empty:
        return np.nan
    grouped = [x["v"].to_numpy() for _, x in df.groupby("g")]
    if len(grouped) < 2:
        return np.nan
    try:
        _, p = kruskal(*grouped)
        return float(p)
    except Exception:
        return np.nan


def main():
    ap = argparse.ArgumentParser(
        description="Compute Δ4, Δ8 and AUC(0–8) from log10 amino acid table; Kruskal-Wallis across supplements; BH(FDR)."
    )
    ap.add_argument("--input", required=True, help="Input TSV/TXT (tab-separated) with columns: participant, supplement, week, amino acids...")
    ap.add_argument("--outdir", default="aa_delta_auc_out", help="Output directory")
    ap.add_argument("--week0", type=float, default=0.0)
    ap.add_argument("--week4", type=float, default=4.0)
    ap.add_argument("--week8", type=float, default=8.0)
    args = ap.parse_args()

    inpath = Path(args.input)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(inpath, sep="\t")

    # Required columns (case-insensitive)
    expected = {"participant", "supplement", "week"}
    cols_lower = {c.lower(): c for c in df.columns}
    missing = [c for c in expected if c not in cols_lower]
    if missing:
        raise SystemExit(f"Missing required columns (case-insensitive): {missing}. Found: {list(df.columns)}")

    df = df.rename(columns={
        cols_lower["participant"]: "participant",
        cols_lower["supplement"]: "supplement",
        cols_lower["week"]: "week",
    })

    df["participant"] = df["participant"].astype(str).str.strip()
    df["supplement"] = df["supplement"].astype(str).str.strip()
    df["week"] = pd.to_numeric(df["week"], errors="coerce")

    aa_cols = [c for c in df.columns if c not in ["participant", "supplement", "week"]]

    for c in aa_cols:
        if df[c].dtype == object:
            df[c] = df[c].astype(str).str.replace(",", ".", regex=False)
        df[c] = pd.to_numeric(df[c], errors="coerce")

    # Safety: participant belongs to exactly one supplement
    supp_counts = df.groupby("participant")["supplement"].nunique(dropna=True)
    bad_participants = supp_counts[supp_counts > 1]
    if not bad_participants.empty:
        examples = bad_participants.head(10).index.tolist()
        raise SystemExit(
            "ERROR: Some participants appear in more than one supplement group. "
            f"Example participants (first 10): {examples}. "
            "Fix input (participant -> exactly one supplement)."
        )

    # Safety: no duplicate (participant, week)
    dup = df.duplicated(subset=["participant", "week"], keep=False)
    if dup.any():
        dups = df.loc[dup, ["participant", "supplement", "week"]].sort_values(["participant", "week"])
        sample = dups.head(20).to_string(index=False)
        raise SystemExit(
            "ERROR: Duplicate rows detected for the same (participant, week). "
            "First duplicates:\n" + sample
        )

    # Pivot
    pivot = df.pivot_table(
        index=["participant", "supplement"],
        columns="week",
        values=aa_cols,
        aggfunc="mean",
    )

    w0, w4, w8 = args.week0, args.week4, args.week8

    def col_at(week_value: float) -> pd.DataFrame:
        if week_value in pivot.columns.levels[1]:
            return pivot.xs(week_value, level=1, axis=1)
        return pd.DataFrame(np.nan, index=pivot.index, columns=aa_cols)

    W0 = col_at(w0)
    W4 = col_at(w4)
    W8 = col_at(w8)

    # Δ4: only requires week0 and week4
    delta4 = W4 - W0

    # Δ8: only requires week0 and week8
    delta8 = W8 - W0

    # AUC: only if all 3 weeks present for that participant+supplement (per AA)
    auc08 = compute_auc_trapz(W0, W4, W8, dt1=(w4 - w0), dt2=(w8 - w4))

    # mask AUC where any of {W0,W4,W8} is missing (per cell)
    complete_mask = W0.notna() & W4.notna() & W8.notna()
    auc08 = auc08.where(complete_mask, np.nan)

    # Save per-participant tables
    delta4.reset_index().to_csv(outdir / "delta4_per_participant.tsv", sep="\t", index=False, float_format="%.6f")
    delta8.reset_index().to_csv(outdir / "delta8_per_participant.tsv", sep="\t", index=False, float_format="%.6f")
    auc08.reset_index().to_csv(outdir / "auc08_per_participant.tsv", sep="\t", index=False, float_format="%.6f")

    # N per supplement for each outcome (counts ignoring NaN; per AA differs, so we summarize per supplement overall too)
    # We'll compute N per supplement for each AA separately and save as long.
    def n_by_supp(df_metric: pd.DataFrame, name: str) -> pd.DataFrame:
        tmp = df_metric.reset_index()
        out = []
        for aa in aa_cols:
            counts = tmp.groupby("supplement")[aa].apply(lambda s: int(s.notna().sum()))
            for supp, n in counts.items():
                out.append({"metric": name, "amino_acid": aa, "supplement": supp, "N": n})
        return pd.DataFrame(out)

    n_table = pd.concat([
        n_by_supp(delta4, "delta4"),
        n_by_supp(delta8, "delta8"),
        n_by_supp(auc08, "auc08"),
    ], ignore_index=True)
    n_table.to_csv(outdir / "N_per_supplement.tsv", sep="\t", index=False)

    # Kruskal–Wallis + BH
    groups = delta4.reset_index()["supplement"]
    d4_vals = delta4.reset_index(drop=True)
    d8_vals = delta8.reset_index(drop=True)
    auc_vals = auc08.reset_index(drop=True)

    p_d4 = {aa: kruskal_by_group(d4_vals[aa], groups) for aa in aa_cols}
    p_d8 = {aa: kruskal_by_group(d8_vals[aa], groups) for aa in aa_cols}
    p_auc = {aa: kruskal_by_group(auc_vals[aa], groups) for aa in aa_cols}

    res = pd.DataFrame({
        "amino_acid": aa_cols,
        "p_delta4": [p_d4[a] for a in aa_cols],
        "p_delta8": [p_d8[a] for a in aa_cols],
        "p_auc08": [p_auc[a] for a in aa_cols],
    })

    res["q_delta4_bh"] = bh_fdr(res["p_delta4"])
    res["q_delta8_bh"] = bh_fdr(res["p_delta8"])
    res["q_auc08_bh"] = bh_fdr(res["p_auc08"])

    res_sorted = res.sort_values(["q_auc08_bh", "q_delta8_bh", "q_delta4_bh"], na_position="last")
    res_sorted.to_csv(outdir / "kw_bh_summary.tsv", sep="\t", index=False, float_format="%.6g")

    print(f"OK. Wygenerowano pliki w: {outdir.resolve()}")
    print("Najważniejszy wynik:", (outdir / "kw_bh_summary.tsv").name)
    print("Dodatkowo:", (outdir / "N_per_supplement.tsv").name, "(ile osób weszło do Δ4/Δ8/AUC dla każdego aminokwasu)")


if __name__ == "__main__":
    main()

