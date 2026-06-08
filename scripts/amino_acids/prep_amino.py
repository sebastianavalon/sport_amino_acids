#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Purpose: Prepare amino-acid wide/long TSV files and log transforms.
# Usage: see README.md.


"""
prepare_aa_tsv.py

Wejście: 2 pliki (osocze i mocz), każdy zawiera m.in.:
code, Lokalizacja, Typ_produktu, Uczestnik, Czas, rodzaj, + kolumny aminokwasów

Wyjście (dla każdego pliku osobno):
- Opcja A (wide): uczestnik, czas, suplement + wszystkie aminokwasy
- Opcja B (long): uczestnik, czas, suplement, aminokwas, wartosc
- Dodatkowo wersje log2 i log10 dla obu opcji.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import re
import sys
from typing import List, Optional

import numpy as np
import pandas as pd


# --- Twoje mapowanie kolumn (priorytet) ---
DEFAULT_COLMAP = {
    "suplement": ["Typ_produktu", "typ_produktu", "typ produktu", "suplement", "supplement"],
    "uczestnik": ["Uczestnik", "uczestnik", "participant", "subject"],
    "czas": ["Czas", "czas", "week", "tydzien", "tydzień", "time", "timepoint"],
}

# Kolumny meta do wyrzucenia (nawet jeśli nie są w keep_cols)
DROP_META = {
    "code", "kod", "sample", "sample_id",
    "lokalizacja", "pochodzenie", "origin",
    "rodzaj", "matrix", "matryca"
}

FLOAT_FMT = "%.6f"
TIME_NUMBER_RE = re.compile(r"(-?\d+(\.\d+)?)")


def read_table(path: Path) -> pd.DataFrame:
    suf = path.suffix.lower()
    if suf in [".xlsx", ".xls"]:
        return pd.read_excel(path)
    if suf == ".tsv":
        return pd.read_csv(path, sep="\t")
    if suf == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep=None, engine="python")


def normalize_colname(s: str) -> str:
    s = str(s).strip().lower()
    repl = {
        "ł": "l", "ś": "s", "ć": "c", "ń": "n", "ó": "o", "ż": "z", "ź": "z", "ą": "a", "ę": "e"
    }
    for k, v in repl.items():
        s = s.replace(k, v)
    s = s.replace(" ", "_")
    return s


def find_column(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    # exact match first (case-insensitive-ish)
    norm_to_orig = {normalize_colname(c): c for c in df.columns}
    for cand in candidates:
        key = normalize_colname(cand)
        if key in norm_to_orig:
            return norm_to_orig[key]
    # substring match fallback
    cols_norm = [(normalize_colname(c), c) for c in df.columns]
    for cand in candidates:
        key = normalize_colname(cand)
        for cn, orig in cols_norm:
            if key in cn:
                return orig
    return None


def coerce_time_to_numeric(x) -> Optional[float]:
    if pd.isna(x):
        return None
    s = str(x).strip().lower()
    m = TIME_NUMBER_RE.search(s)
    if m:
        try:
            return float(m.group(1))
        except Exception:
            return None
    return None


def guess_amino_acid_columns(df: pd.DataFrame, keep_cols: List[str]) -> List[str]:
    keep_set = set(keep_cols)
    aa_cols = []
    for c in df.columns:
        if c in keep_set:
            continue
        cn = normalize_colname(c)
        if cn in DROP_META:
            continue
        aa_cols.append(c)
    return aa_cols


def safe_log_transform_wide(df_wide: pd.DataFrame, aa_cols: List[str], base: str) -> pd.DataFrame:
    df = df_wide.copy()

    # konwersja na numeric + przecinki dziesiętne
    for c in aa_cols:
        if df[c].dtype == object:
            df[c] = df[c].astype(str).str.replace(",", ".", regex=False)
        df[c] = pd.to_numeric(df[c], errors="coerce")

    # pseudolicznik per kolumna dla wartości <= 0
    pseudo = {}
    for c in aa_cols:
        vals = df[c].to_numpy(dtype=float)
        pos = vals[np.isfinite(vals) & (vals > 0)]
        pseudo[c] = (0.5 * np.nanmin(pos)) if pos.size else 1e-9

    for c in aa_cols:
        add = pseudo[c]
        mask = df[c].notna() & (df[c] <= 0)
        df.loc[mask, c] = df.loc[mask, c] + add

    if base == "log2":
        for c in aa_cols:
            df[c] = np.log2(df[c])
    elif base == "log10":
        for c in aa_cols:
            df[c] = np.log10(df[c])
    else:
        raise ValueError("base must be 'log2' or 'log10'")

    return df


def wide_to_long(df_wide: pd.DataFrame, id_cols: List[str], aa_cols: List[str]) -> pd.DataFrame:
    return df_wide.melt(
        id_vars=id_cols,
        value_vars=aa_cols,
        var_name="aminokwas",
        value_name="wartosc",
    )


def process_one(infile: Path, outdir: Path, label: str) -> None:
    df0 = read_table(infile)

    col_supp = find_column(df0, DEFAULT_COLMAP["suplement"])
    col_subj = find_column(df0, DEFAULT_COLMAP["uczestnik"])
    col_time = find_column(df0, DEFAULT_COLMAP["czas"])

    missing = [namre for name, col in [("Typ_produktu", col_supp), ("Uczestnik", col_subj), ("Czas", col_time)] if col is None]
    if missing:
        raise RuntimeError(
            f"[{label}] Nie znalazłem kolumn: {missing}. Dostępne kolumny: {list(df0.columns)}"
        )

    df = df0.copy()

    # rename do spójnych nazw
    df = df.rename(columns={col_supp: "suplement", col_subj: "uczestnik", col_time: "czas_raw"})

    # czas -> liczbowy (0/4/8)
    df["czas"] = df["czas_raw"].apply(coerce_time_to_numeric)
    if df["czas"].isna().all():
        df["czas"] = pd.to_numeric(df["czas_raw"], errors="coerce")

    keep_cols = ["uczestnik", "czas", "suplement"]

    # wyrzuć jawnie meta, jeśli są
    drop_actual = []
    for c in df.columns:
        if normalize_colname(c) in DROP_META:
            drop_actual.append(c)
    if drop_actual:
        df = df.drop(columns=drop_actual, errors="ignore")

    aa_cols = guess_amino_acid_columns(df, keep_cols + ["czas_raw"])

    df_wide = df[keep_cols + aa_cols].copy()

    outdir.mkdir(parents=True, exist_ok=True)

    # A: wide
    df_wide.to_csv(outdir / f"{label}__A_wide.tsv", sep="\t", index=False, float_format=FLOAT_FMT)

    # B: long
    df_long = wide_to_long(df_wide, id_cols=keep_cols, aa_cols=aa_cols)
    df_long.to_csv(outdir / f"{label}__B_long.tsv", sep="\t", index=False, float_format=FLOAT_FMT)

    # log2/log10
    for base in ["log2", "log10"]:
        df_wide_log = safe_log_transform_wide(df_wide, aa_cols=aa_cols, base=base)
        df_wide_log.to_csv(outdir / f"{label}__A_wide__{base}.tsv", sep="\t", index=False, float_format=FLOAT_FMT)

        df_long_log = wide_to_long(df_wide_log, id_cols=keep_cols, aa_cols=aa_cols)
        df_long_log.to_csv(outdir / f"{label}__B_long__{base}.tsv", sep="\t", index=False, float_format=FLOAT_FMT)

    print(f"[{label}] OK -> {outdir}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plasma", required=True, help="Plik osocza (csv/tsv/xlsx)")
    ap.add_argument("--urine", required=True, help="Plik moczu (csv/tsv/xlsx)")
    ap.add_argument("--outdir", default="output_tsv", help="Katalog wynikowy (domyślnie output_tsv)")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    process_one(Path(args.plasma), outdir, label="osocze")
    process_one(Path(args.urine), outdir, label="mocz")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(1)

