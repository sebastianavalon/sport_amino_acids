#!/usr/bin/env python3
# Purpose: Build the integrated analytic table and derived variables.
# Usage: see README.md.

"""
Amino Acid Integration Pipeline
================================
Merges amino acid (plasma + urine), SECA body composition, and blood biochemistry
data into a unified analytic table. Computes derived variables (sums, deltas, ratios)
and exports special files for PLS-PM and network analysis.
"""

import os
import re
import warnings
import numpy as np
import pandas as pd

warnings.filterwarnings('ignore', category=FutureWarning)

# ============================================================
# CONFIGURATION
# ============================================================

DATA_DIR = os.path.dirname(os.path.abspath(__file__))
OUTPUT_DIR = os.path.join(DATA_DIR, 'output')
os.makedirs(OUTPUT_DIR, exist_ok=True)

# Amino acid functional groups
BCAA = ['Leucine', 'Isoleucine', 'Valine']
EAA = BCAA + ['Threonine', 'Methionine', 'Phenylalanine', 'Tryptophan', 'Lysine', 'Histidine']
NEAA = ['Glycine', 'Alanine', 'Serine', 'Proline', 'Asparagine', 'Glutamine',
        'Arginine', 'Tyrosine', 'Aspartic acid', 'Glutamic acid']
OTHER_AA = ['Sarcosine', 'Beta-alanine', 'Ornithine', 'Citrulline', 'Homoarginine', 'GABA', 'Taurine']

# Blood code mapping: B -> supplement group
GROUP_MAP = {1: 'WPC', 2: 'RPI', 3: 'PPI', 4: 'MIX'}

# Clean column names for blood data (21 columns, by position)
BLOOD_COLS_CLEAN = [
    'sample_code', 'supplement', 'sodium', 'potassium', 'chloride',
    'cholesterol', 'triglycerides', 'hdl', 'ldl', 'non_hdl',
    'albumin', 'total_protein', 'bilirubin', 'urea', 'creatinine',
    'uric_acid', 'AST', 'ALT', 'GGT', 'LDH', 'CRP'
]

BLOOD_NUMERIC_COLS = BLOOD_COLS_CLEAN[2:]  # everything after sample_code and supplement

# SECA columns to extract (pattern -> clean name)
SECA_TARGET_COLS = {
    'BMI value': 'BMI',
    'Masa cia': 'body_mass',
    'Relative fat mass value': 'relative_fat_mass',
    'Fat-free mass value': 'fat_free_mass',
    'Skeletal muscle mass value': 'SMM',
    'Total Body Water value': 'TBW',
    'Extracellular water value': 'ECW',
    'waist circumference value': 'waist_circumference',
    'FFMI value': 'FFMI',
    'visceral adipose tissue value': 'visceral_fat',
    'Ecw by Tbw value': 'ECW_TBW',
    'PhaseAngle value': 'PhaseAngle',
    'Bioelectric impedance vector analysis R value': 'BIVA_R',
    'Bioelectric impedance vector analysis Xc value': 'BIVA_Xc',
}

# ============================================================
# PHASE 1: LOAD AND CLEAN
# ============================================================

def load_amino_acids():
    """Load and clean urine + plasma amino acid data."""
    print("=" * 60)
    print("PHASE 1a: Loading amino acid data...")

    # --- Urine ---
    mocz = pd.read_csv(os.path.join(DATA_DIR, 'mocz__A_wide__log10.txt'), sep='\t')
    mocz.columns = mocz.columns.str.strip()
    mocz = mocz.rename(columns={'uczestnik': 'participant', 'czas': 'week', 'suplement': 'supplement'})
    mocz['matrix'] = 'urine'

    # --- Plasma ---
    osocze = pd.read_csv(os.path.join(DATA_DIR, 'osocze__A_wide__log10.txt'), sep='\t')
    osocze.columns = osocze.columns.str.strip()
    osocze['matrix'] = 'plasma'

    # Ensure consistent column names
    diff = set(mocz.columns) ^ set(osocze.columns)
    if diff:
        print(f"  WARNING: Column mismatch between mocz/osocze: {diff}")

    # Combine
    aa = pd.concat([mocz, osocze], ignore_index=True)
    aa['week'] = aa['week'].astype(int)

    # Get amino acid columns
    id_cols = {'participant', 'week', 'supplement', 'matrix'}
    aa_cols = [c for c in aa.columns if c not in id_cols]

    print(f"  Urine:  {len(mocz)} rows")
    print(f"  Plasma: {len(osocze)} rows")
    print(f"  Combined: {len(aa)} rows, {aa['participant'].nunique()} participants")
    print(f"  Amino acids ({len(aa_cols)}): {aa_cols}")

    return aa, aa_cols


def parse_blood_code(code):
    """Parse blood sample code A.B.CC -> (code_prefix, group_code, participant_id)."""
    parts = str(code).split('.')
    if len(parts) != 3:
        return None, None, None
    a = parts[0]
    b = int(parts[1])
    cc = parts[2].zfill(2)
    return a, b, f"participant_{cc}"


def clean_blood_value(val):
    """Clean a single blood value: handle '<X', 'brak', commas, text."""
    if pd.isna(val):
        return np.nan
    s = str(val).strip()
    if s.lower() == 'brak' or s == '' or s == '-':
        return np.nan
    # Handle '<' values (below LOD) -> use LOD/2
    if s.startswith('<'):
        num_part = s[1:].replace(',', '.')
        try:
            return float(num_part) / 2
        except ValueError:
            return np.nan
    # Handle text entries (like LDL not calculated)
    cleaned = s.replace(',', '.').replace(' ', '')
    if re.search(r'[a-zA-ZąćęłńóśźżĄĆĘŁŃÓŚŹŻ]', cleaned):
        return np.nan
    # Check for multiple dots (e.g., "10.3.2" -> error)
    if cleaned.count('.') > 1:
        return np.nan
    try:
        return float(cleaned)
    except ValueError:
        return np.nan


def load_blood():
    """Load and decode blood biochemistry data from 3 timepoint files."""
    print("\nPHASE 1b: Loading blood data...")

    timepoint_files = {
        0: 'KREW UŁOZONA_czas_0.txt',
        4: 'KREW UŁOZONA_czas_1.txt',
        8: 'KREW UŁOZONA_czas_2.txt',
    }

    frames = []
    for week, fname in timepoint_files.items():
        fpath = os.path.join(DATA_DIR, fname)
        df = None
        for enc in ['utf-8', 'latin-1', 'cp1252']:
            try:
                df = pd.read_csv(fpath, sep='\t', encoding=enc, dtype=str)
                break
            except (UnicodeDecodeError, Exception):
                continue
        if df is None:
            print(f"  ERROR: Could not read {fname}")
            continue

        # Rename columns by position
        df.columns = BLOOD_COLS_CLEAN[:len(df.columns)]
        df['week'] = week
        frames.append(df)
        print(f"  {fname}: {len(df)} rows")

    blood = pd.concat(frames, ignore_index=True)

    # Parse sample codes
    parsed = blood['sample_code'].apply(parse_blood_code)
    blood['code_prefix'] = [p[0] for p in parsed]
    blood['group_code'] = [p[1] for p in parsed]
    blood['participant'] = [p[2] for p in parsed]
    blood['group'] = blood['group_code'].map(GROUP_MAP)

    # Validate: group from code should match supplement column
    valid = blood.dropna(subset=['group'])
    mismatches = valid[valid['group'] != valid['supplement']]
    if len(mismatches) > 0:
        print(f"  WARNING: {len(mismatches)} group/supplement mismatches!")
        print(mismatches[['sample_code', 'supplement', 'group']].head(10))
    else:
        print("  Group/supplement validation: OK (100% match)")

    # Clean numeric values
    for col in BLOOD_NUMERIC_COLS:
        if col in blood.columns:
            blood[col] = blood[col].apply(clean_blood_value)

    blood = blood.dropna(subset=['participant'])
    blood['supplement'] = blood['group']

    # --- Fix known data-entry errors in source file ---
    # LDL 7822 → 78.22 (missing decimal; confirmed by Friedewald: 169.9-72.5-95.9/5=78.22)
    mask_ldl = (blood['participant'] == 'participant_47') & (blood['week'] == 0) & (blood['ldl'] == 7822.0)
    if mask_ldl.sum():
        blood.loc[mask_ldl, 'ldl'] = 78.22
        print("  FIX: participant_47 W0 LDL 7822 → 78.22")
    # Creatinine 10.4 → 1.04 (missing decimal; same participant W4=0.97)
    mask_cr = (blood['participant'] == 'participant_16') & (blood['week'] == 0) & (blood['creatinine'] == 10.4)
    if mask_cr.sum():
        blood.loc[mask_cr, 'creatinine'] = 1.04
        print("  FIX: participant_16 W0 creatinine 10.4 → 1.04")

    # Select final columns
    keep_cols = ['participant', 'supplement', 'week', 'sample_code', 'code_prefix'] + BLOOD_NUMERIC_COLS
    blood = blood[[c for c in keep_cols if c in blood.columns]]

    # Verify code_prefix consistency per participant
    prefix_check = blood.groupby('participant')['code_prefix'].nunique()
    inconsistent = prefix_check[prefix_check > 1]
    if len(inconsistent):
        print(f"  WARNING: {len(inconsistent)} participants with varying code_prefix")
    else:
        print("  Code_prefix consistency: OK")

    print(f"  Combined: {len(blood)} rows, {blood['participant'].nunique()} participants")
    return blood


def load_seca():
    """Load and reduce SECA body composition data."""
    print("\nPHASE 1c: Loading SECA data...")

    seca_raw = None
    for enc in ['utf-8', 'latin-1', 'cp1252']:
        try:
            seca_raw = pd.read_csv(os.path.join(DATA_DIR, 'SECA.txt'), sep='\t', encoding=enc)
            break
        except (UnicodeDecodeError, Exception):
            continue

    print(f"  Raw: {seca_raw.shape[0]} rows, {seca_raw.shape[1]} columns")

    # Extract timepoint from id column (format: A.B.CC-T where T=0,1,2 -> week=0,4,8)
    tp_map = {0: 0, 1: 4, 2: 8}
    def extract_timepoint(id_val):
        m = re.search(r'-(\d+)$', str(id_val))
        return tp_map.get(int(m.group(1)), np.nan) if m else np.nan

    seca_raw['week'] = seca_raw['id'].apply(extract_timepoint)

    # Rename participant and supplement columns
    seca_raw = seca_raw.rename(columns={'uczestnik': 'participant', 'Typ_produktu': 'supplement'})

    # Find target SECA columns using partial matching
    selected = {'participant': 'participant', 'supplement': 'supplement', 'week': 'week'}
    for pattern, clean_name in SECA_TARGET_COLS.items():
        matched = [c for c in seca_raw.columns if pattern in c]
        if matched:
            # Take the first exact-ish match, prefer exact
            exact = [c for c in matched if c.strip() == pattern.strip()]
            col = exact[0] if exact else matched[0]
            selected[col] = clean_name
        else:
            print(f"  WARNING: Could not find column matching '{pattern}'")

    seca = seca_raw[list(selected.keys())].copy()
    seca.columns = [selected[c] for c in seca.columns]

    # Convert to numeric (handle dashes, commas)
    for col in seca.columns:
        if col in ('participant', 'supplement', 'week'):
            continue
        seca[col] = seca[col].astype(str).str.replace(',', '.').str.strip()
        seca[col] = seca[col].replace(['-', '', 'nan', 'None'], np.nan)
        seca[col] = pd.to_numeric(seca[col], errors='coerce')

    # Drop rows where timepoint couldn't be parsed
    seca = seca.dropna(subset=['week'])
    seca['week'] = seca['week'].astype(int)

    print(f"  Reduced: {seca.shape[0]} rows, {seca.shape[1]} columns")
    print(f"  Unique participants: {seca['participant'].nunique()}")
    print(f"  Extracted SECA columns: {[c for c in seca.columns if c not in ('participant','supplement','week')]}")

    return seca


def cross_validate(aa, blood, seca):
    """Cross-validate participant IDs and groups. Build presence table."""
    print("\n" + "=" * 60)
    print("PHASE 1d: Cross-validation...")

    aa_parts = set(aa['participant'].unique())
    blood_parts = set(blood['participant'].unique())
    seca_parts = set(seca['participant'].unique())
    all_parts = sorted(aa_parts | blood_parts | seca_parts)

    print(f"  AA participants:    {len(aa_parts)}")
    print(f"  Blood participants: {len(blood_parts)}")
    print(f"  SECA participants:  {len(seca_parts)}")
    print(f"  Union (total):      {len(all_parts)}")
    print(f"  In all 3 sources:   {len(aa_parts & blood_parts & seca_parts)}")
    print(f"  AA only:            {sorted(aa_parts - blood_parts - seca_parts)}")
    print(f"  Blood only:         {sorted(blood_parts - aa_parts - seca_parts)}")
    print(f"  SECA only:          {sorted(seca_parts - aa_parts - blood_parts)}")

    # Build presence table
    rows = []
    for p in all_parts:
        groups = set()
        for df in [aa, blood, seca]:
            sub = df[df['participant'] == p]
            if len(sub):
                groups.update(sub['supplement'].dropna().unique())

        row = {'participant': p, 'group': '/'.join(sorted(groups)) if groups else ''}
        for src_name, df in [('aa', aa[aa['matrix'] == 'plasma']), ('blood', blood), ('seca', seca)]:
            sub = df[df['participant'] == p]
            weeks = sorted(sub['week'].unique()) if len(sub) else []
            row[f'{src_name}_weeks'] = ','.join(map(str, weeks))
            row[f'{src_name}_n_tp'] = len(weeks)
            row[f'in_{src_name}'] = len(weeks) > 0

        row['n_sources'] = sum([row['in_aa'], row['in_blood'], row['in_seca']])
        rows.append(row)

    presence = pd.DataFrame(rows)
    presence.to_csv(os.path.join(OUTPUT_DIR, 'presence_table.csv'), index=False)
    print(f"\n  Presence table: {len(presence)} participants saved")

    # Check group consistency
    issues = []
    for p in all_parts:
        gs = {}
        for src_name, df in [('aa', aa), ('blood', blood), ('seca', seca)]:
            sub = df[df['participant'] == p]
            if len(sub):
                gs[src_name] = set(sub['supplement'].dropna().unique())
        all_g = set()
        for v in gs.values():
            all_g.update(v)
        if len(all_g) > 1:
            issues.append((p, gs))

    if issues:
        print(f"\n  WARNING: {len(issues)} participants with group inconsistencies:")
        for p, gs in issues[:10]:
            print(f"    {p}: {gs}")
    else:
        print("  Group consistency across sources: OK")

    return presence


# ============================================================
# PHASE 2: DERIVED VARIABLES
# ============================================================

def compute_aa_sums(aa, aa_cols):
    """Compute BCAA, EAA, NEAA, Total_AA sums (linear scale from log10, then re-log10)."""
    print("\n" + "=" * 60)
    print("PHASE 2a: Computing amino acid sums...")

    available = set(aa_cols)
    all_unique = list(dict.fromkeys(BCAA + [a for a in EAA if a not in BCAA] +
                                     [a for a in NEAA] + OTHER_AA))

    groups = {
        'BCAA': [a for a in BCAA if a in available],
        'EAA': [a for a in EAA if a in available],
        'NEAA': [a for a in NEAA if a in available],
        'Total_AA': [a for a in all_unique if a in available],
    }

    for name, cols in groups.items():
        if cols:
            linear = aa[cols].apply(lambda x: 10**x).sum(axis=1)
            aa[f'{name}_sum_log10'] = np.log10(linear)
            aa[f'{name}_sum_linear'] = linear
            print(f"  {name}: {len(cols)} AA -> {name}_sum_log10, {name}_sum_linear")

    return aa


def compute_deltas(df, value_cols, id_cols):
    """Compute delta_4 = week4 - week0, delta_8 = week8 - week0 (on log10 scale)."""
    print("PHASE 2b: Computing deltas...")

    baseline = df[df['week'] == 0].set_index(id_cols)
    frames = []

    for tw in [4, 8]:
        target = df[df['week'] == tw].set_index(id_cols)
        common = baseline.index.intersection(target.index)
        if len(common) == 0:
            continue
        delta = target.loc[common, value_cols] - baseline.loc[common, value_cols]
        delta = delta.reset_index()
        delta['week'] = tw
        delta.columns = [f'delta_{c}' if c in value_cols else c for c in delta.columns]
        frames.append(delta)

    result = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    print(f"  Delta rows: {len(result)}")
    return result


def compute_auc(df, value_cols, id_cols):
    """Compute AUC_0_8 using trapezoidal rule (weeks 0, 4, 8)."""
    print("PHASE 2c: Computing AUC...")

    rows = []
    for keys, grp in df.groupby(id_cols):
        weeks_present = set(grp['week'].unique())
        if not {0, 4, 8}.issubset(weeks_present):
            continue
        w0 = grp[grp['week'] == 0][value_cols].values.flatten()
        w4 = grp[grp['week'] == 4][value_cols].values.flatten()
        w8 = grp[grp['week'] == 8][value_cols].values.flatten()
        # Trapezoid: (4/2)*(y0+y4) + (4/2)*(y4+y8) = 2*y0 + 4*y4 + 2*y8
        auc = 2 * w0 + 4 * w4 + 2 * w8
        row = dict(zip(id_cols, keys if isinstance(keys, tuple) else [keys]))
        for i, col in enumerate(value_cols):
            row[f'AUC_{col}'] = auc[i]
        rows.append(row)

    result = pd.DataFrame(rows)
    print(f"  AUC rows: {len(result)}")
    return result


def compute_urine_plasma_ratio(aa, aa_cols):
    """Compute log10(urine/plasma) = log10_urine - log10_plasma for each amino acid."""
    print("PHASE 2d: Computing urine/plasma ratios...")

    idx_cols = ['participant', 'supplement', 'week']
    urine = aa[aa['matrix'] == 'urine'].set_index(idx_cols)
    plasma = aa[aa['matrix'] == 'plasma'].set_index(idx_cols)

    common = urine.index.intersection(plasma.index)
    ratio = urine.loc[common, aa_cols] - plasma.loc[common, aa_cols]
    ratio = ratio.reset_index()
    ratio.columns = [f'ratio_log10_{c}' if c in aa_cols else c for c in ratio.columns]

    print(f"  Ratio rows: {len(ratio)}")
    return ratio


# ============================================================
# PHASE 3: MERGE FINAL TABLE
# ============================================================

def build_final_table(aa, aa_cols, blood, seca, deltas_aa, auc_aa, ratios,
                      deltas_seca, deltas_blood):
    """Build the final wide analytic table merging all sources."""
    print("\n" + "=" * 60)
    print("PHASE 3: Building final analytic table...")

    id_vars = ['participant', 'supplement', 'week']
    sum_cols = [c for c in aa.columns if '_sum_' in c]
    val_cols = aa_cols + sum_cols

    # Pivot AA to wide: separate plasma/urine
    plasma = aa[aa['matrix'] == 'plasma'][id_vars + val_cols].copy()
    urine  = aa[aa['matrix'] == 'urine'][id_vars + val_cols].copy()
    plasma = plasma.rename(columns={c: f'{c}_plasma' for c in val_cols})
    urine  = urine.rename(columns={c: f'{c}_urine' for c in val_cols})

    merged = pd.merge(plasma, urine, on=id_vars, how='outer')
    print(f"  AA wide: {merged.shape}")

    # Merge SECA
    merged = pd.merge(merged, seca, on=id_vars, how='outer')
    print(f"  + SECA: {merged.shape}")

    # Merge blood (drop auxiliary cols)
    blood_for_merge = blood.drop(columns=['sample_code', 'code_prefix'], errors='ignore')
    merged = pd.merge(merged, blood_for_merge, on=id_vars, how='outer')
    print(f"  + Blood: {merged.shape}")

    # Merge ratios
    if len(ratios) > 0:
        ratio_val_cols = [c for c in ratios.columns if c.startswith('ratio_log10_')]
        merged = pd.merge(merged, ratios[id_vars + ratio_val_cols], on=id_vars, how='left')

    # Merge AA deltas (split by matrix)
    if len(deltas_aa) > 0:
        d_cols = [c for c in deltas_aa.columns if c.startswith('delta_')]
        for mx in ['plasma', 'urine']:
            d = deltas_aa[deltas_aa['matrix'] == mx].drop(columns=['matrix'], errors='ignore')
            d = d.rename(columns={c: f'{c}_{mx}' for c in d_cols})
            merged = pd.merge(merged, d, on=id_vars, how='left')

    # Merge SECA deltas
    if len(deltas_seca) > 0:
        merged = pd.merge(merged, deltas_seca, on=id_vars, how='left')

    # Merge blood deltas
    if len(deltas_blood) > 0:
        merged = pd.merge(merged, deltas_blood, on=id_vars, how='left')

    # Merge AUC (no week dimension — broadcast to all weeks)
    if len(auc_aa) > 0:
        for mx in ['plasma', 'urine']:
            a = auc_aa[auc_aa['matrix'] == mx].drop(columns=['matrix'], errors='ignore')
            a_cols = [c for c in a.columns if c.startswith('AUC_')]
            a = a.rename(columns={c: f'{c}_{mx}' for c in a_cols})
            merged = pd.merge(merged, a, on=['participant', 'supplement'], how='left')

    # Completeness flags
    plasma_val = [c for c in merged.columns if c.endswith('_plasma') and
                  not c.startswith(('delta_', 'AUC_', 'ratio_'))][:3]
    seca_val = [c for c in SECA_TARGET_COLS.values() if c in merged.columns][:3]
    blood_val = [c for c in BLOOD_NUMERIC_COLS if c in merged.columns][:3]

    merged['has_aa']    = merged[plasma_val].notna().any(axis=1) if plasma_val else False
    merged['has_seca']  = merged[seca_val].notna().any(axis=1) if seca_val else False
    merged['has_blood'] = merged[blood_val].notna().any(axis=1) if blood_val else False
    merged['completeness'] = merged[['has_aa', 'has_seca', 'has_blood']].sum(axis=1).astype(int)

    merged = merged.sort_values(['participant', 'week']).reset_index(drop=True)

    outpath = os.path.join(OUTPUT_DIR, 'final_analytic_table.csv')
    merged.to_csv(outpath, index=False)
    print(f"\n  Final: {merged.shape[0]} rows x {merged.shape[1]} columns")
    print(f"  Saved: {outpath}")

    return merged


# ============================================================
# PHASE 4: SPECIAL FILES
# ============================================================

def build_pls_pm(merged, aa_cols):
    """Build PLS-PM blocks file with 5 blocks."""
    print("\n" + "=" * 60)
    print("PHASE 4a: Building PLS-PM blocks...")

    id_vars = ['participant', 'supplement', 'week']

    blocks = {
        'diet': ['supplement'],
        'plasma_aa': ([f'{g}_sum_log10_plasma' for g in ['BCAA', 'EAA', 'NEAA', 'Total_AA']] +
                      [f'{a}_plasma' for a in aa_cols]),
        'urine_aa': ([f'{g}_sum_log10_urine' for g in ['BCAA', 'EAA', 'NEAA', 'Total_AA']] +
                     [f'{a}_urine' for a in aa_cols]),
        'body_composition': list(SECA_TARGET_COLS.values()),
        'blood_biochemistry': BLOOD_NUMERIC_COLS,
    }

    # Filter to columns that exist
    blocks = {k: [c for c in v if c in merged.columns] for k, v in blocks.items()}
    all_cols = id_vars + [c for bl in blocks.values() for c in bl]
    all_cols = list(dict.fromkeys(all_cols))

    pls = merged[all_cols].copy()
    pls.to_csv(os.path.join(OUTPUT_DIR, 'pls_pm_blocks.csv'), index=False)

    # Save block definitions
    with open(os.path.join(OUTPUT_DIR, 'pls_pm_block_definitions.txt'), 'w') as f:
        for bname, bcols in blocks.items():
            f.write(f"\n[{bname}]\n")
            for c in bcols:
                f.write(f"  {c}\n")

    print(f"  PLS-PM: {pls.shape[0]} rows, {pls.shape[1]} cols")
    for bname, bcols in blocks.items():
        print(f"    {bname}: {len(bcols)} variables")


def build_network_files(merged, aa_cols):
    """Build 3 versions of network analysis file (raw, delta, z-score)."""
    print("\nPHASE 4b: Building network analysis files...")

    id_vars = ['participant', 'supplement', 'week']

    net_plasma = [f'{a}_plasma' for a in aa_cols if f'{a}_plasma' in merged.columns]
    net_urine  = [f'{a}_urine' for a in aa_cols if f'{a}_urine' in merged.columns]
    net_ratios = [c for c in merged.columns if c.startswith('ratio_log10_')]
    net_seca   = [c for c in ['relative_fat_mass', 'SMM', 'PhaseAngle', 'ECW_TBW',
                               'visceral_fat', 'waist_circumference', 'BMI', 'FFMI', 'body_mass']
                  if c in merged.columns]
    net_blood  = [c for c in ['cholesterol', 'hdl', 'ldl', 'CRP', 'albumin',
                               'triglycerides', 'uric_acid', 'creatinine']
                  if c in merged.columns]

    net_cols = net_plasma + net_urine + net_ratios + net_seca + net_blood

    # Raw
    raw = merged[id_vars + net_cols].copy()
    raw.to_csv(os.path.join(OUTPUT_DIR, 'network_analysis_raw.csv'), index=False)
    print(f"  Raw: {raw.shape}")

    # Delta
    delta_cols = [c for c in merged.columns if c.startswith('delta_')]
    if delta_cols:
        delta = merged[merged['week'].isin([4, 8])][id_vars + delta_cols].copy()
        delta.to_csv(os.path.join(OUTPUT_DIR, 'network_analysis_delta.csv'), index=False)
        print(f"  Delta: {delta.shape}")

    # Z-score
    zs = merged[id_vars + net_cols].copy()
    for col in net_cols:
        vals = zs[col].dropna()
        if len(vals) > 1 and vals.std() > 0:
            zs[col] = (zs[col] - vals.mean()) / vals.std()
    zs.to_csv(os.path.join(OUTPUT_DIR, 'network_analysis_zscore.csv'), index=False)
    print(f"  Z-score: {zs.shape}")


# ============================================================
# PHASE 5: QUALITY REPORT
# ============================================================

def quality_report(merged, aa_cols, presence):
    """Generate and print data quality report."""
    print("\n" + "=" * 60)
    print("PHASE 5: Quality report")
    print("=" * 60)

    lines = ["DATA QUALITY REPORT", "=" * 40]

    # 1. Dimensions
    lines.append(f"\n1. DIMENSIONS")
    lines.append(f"   Rows: {merged.shape[0]}, Columns: {merged.shape[1]}")
    lines.append(f"   Participants: {merged['participant'].nunique()}")
    lines.append(f"   Weeks: {sorted(merged['week'].unique())}")
    lines.append(f"   Supplements: {sorted(merged['supplement'].dropna().unique())}")

    # 2. Completeness
    lines.append(f"\n2. COMPLETENESS")
    lines.append(f"   Total participants in presence table: {len(presence)}")
    for src in ['aa', 'blood', 'seca']:
        col = f'{src}_n_tp'
        if col in presence.columns:
            for n in [3, 2, 1, 0]:
                cnt = (presence[col] == n).sum()
                if cnt:
                    lines.append(f"   {src}: {n} timepoints -> {cnt} participants")

    # 3. Missing values (top 30)
    lines.append(f"\n3. MISSING VALUES (top 30)")
    miss = merged.isnull().sum().sort_values(ascending=False)
    miss_pct = (miss / len(merged) * 100).round(1)
    for col, pct in list(miss_pct.items())[:30]:
        if pct > 0:
            lines.append(f"   {col}: {pct}% ({miss[col]}/{len(merged)})")

    # 4. Near-zero variance
    lines.append(f"\n4. NEAR-ZERO VARIANCE (CV < 0.01)")
    for col in merged.select_dtypes(include=[np.number]).columns:
        vals = merged[col].dropna()
        if len(vals) > 1 and vals.mean() != 0:
            cv = abs(vals.std() / vals.mean())
            if cv < 0.01:
                lines.append(f"   {col}: CV={cv:.4f}")

    # 5. Duplicates
    dupes = merged.duplicated(subset=['participant', 'supplement', 'week'], keep=False).sum()
    lines.append(f"\n5. DUPLICATES")
    lines.append(f"   Duplicate (participant+supplement+week) rows: {dupes}")

    report = '\n'.join(lines)
    print(report)

    with open(os.path.join(OUTPUT_DIR, 'quality_report.txt'), 'w') as f:
        f.write(report)


# ============================================================
# MAIN
# ============================================================

def main():
    print("AMINO ACID INTEGRATION PIPELINE (Python)")
    print("=" * 60)

    # Phase 1
    aa, aa_cols = load_amino_acids()
    blood = load_blood()
    seca = load_seca()
    presence = cross_validate(aa, blood, seca)

    # Phase 2
    aa = compute_aa_sums(aa, aa_cols)
    sum_cols = [c for c in aa.columns if '_sum_log10' in c]
    all_val = aa_cols + sum_cols

    deltas_aa = compute_deltas(aa, all_val, id_cols=['participant', 'supplement', 'matrix'])
    auc_aa = compute_auc(aa, all_val, id_cols=['participant', 'supplement', 'matrix'])
    ratios = compute_urine_plasma_ratio(aa, aa_cols)

    # SECA and blood deltas
    seca_num = [c for c in seca.columns if c not in ('participant', 'supplement', 'week')]
    deltas_seca = compute_deltas(seca, seca_num, id_cols=['participant', 'supplement'])
    blood_num = [c for c in BLOOD_NUMERIC_COLS if c in blood.columns]
    deltas_blood = compute_deltas(blood, blood_num, id_cols=['participant', 'supplement'])

    # Phase 3
    merged = build_final_table(aa, aa_cols, blood, seca, deltas_aa, auc_aa, ratios,
                               deltas_seca, deltas_blood)

    # Phase 4
    build_pls_pm(merged, aa_cols)
    build_network_files(merged, aa_cols)

    # Phase 5
    quality_report(merged, aa_cols, presence)

    print("\n" + "=" * 60)
    print("PIPELINE COMPLETE")
    print(f"Output: {OUTPUT_DIR}")
    for f in sorted(os.listdir(OUTPUT_DIR)):
        sz = os.path.getsize(os.path.join(OUTPUT_DIR, f))
        print(f"  {f} ({sz:,} bytes)")


if __name__ == '__main__':
    main()
