#!/usr/bin/env python3
# Purpose: Run the final PLS-PM analysis.
# Usage: see README.md.

"""
Full PLS-PM Model 5 computation + path diagram + outer loadings figure.
Model 5 structure: Diet → {Plasma AA, Urine AA} → AA Retention → Blood → Body
All variables: 26 AA plasma/urine + 26 AA retention ratios + 14 SECA + 19 blood biochemistry.
Algorithm: NIPALS Mode A, centroid inner estimation.
"""

import os, json, re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import matplotlib.patheffects as pe

DATA_DIR   = os.path.dirname(os.path.abspath(__file__))
OUTPUT_DIR = os.path.join(DATA_DIR, 'output')
FIG_DIR    = os.path.join(OUTPUT_DIR, 'figures')
os.makedirs(FIG_DIR, exist_ok=True)

# ============================================================
# STEP 1: LOAD & PREPARE DATA
# ============================================================
print("=" * 60)
print("STEP 1: Loading data...")

pls   = pd.read_csv(os.path.join(OUTPUT_DIR, 'pls_pm_blocks.csv'))
final = pd.read_csv(os.path.join(OUTPUT_DIR, 'final_analytic_table.csv'))

# Merge ratio columns from final_analytic_table
ratio_cols_all = sorted([c for c in final.columns if c.startswith('ratio_log10_')])
merge_key = ['participant', 'supplement', 'week']
pls = pls.merge(final[merge_key + ratio_cols_all], on=merge_key, how='left')

print(f"  Loaded: {pls.shape[0]} rows x {pls.shape[1]} cols")

id_cols = ['participant', 'supplement', 'week']

# Dummy-code supplement (WPC = reference)
for cat in ['RPI', 'PPI', 'MIX']:
    pls[f'supp_{cat}'] = (pls['supplement'] == cat).astype(float)

diet_cols      = ['supp_RPI', 'supp_PPI', 'supp_MIX']
plasma_cols    = sorted([c for c in pls.columns if c.endswith('_plasma')])
urine_cols     = sorted([c for c in pls.columns if c.endswith('_urine')])
retention_cols = sorted([c for c in pls.columns if c.startswith('ratio_log10_')])
seca_cols      = ['BMI', 'body_mass', 'relative_fat_mass', 'fat_free_mass', 'SMM',
                  'TBW', 'ECW', 'waist_circumference', 'FFMI', 'visceral_fat',
                  'ECW_TBW', 'PhaseAngle', 'BIVA_R', 'BIVA_Xc']
blood_cols     = ['sodium', 'potassium', 'chloride', 'cholesterol', 'triglycerides',
                  'hdl', 'ldl', 'non_hdl', 'albumin', 'total_protein', 'bilirubin',
                  'urea', 'creatinine', 'uric_acid', 'AST', 'ALT', 'GGT', 'LDH', 'CRP']

def existing(cols):
    return [c for c in cols if c in pls.columns]

# ── Model 5 blocks (order matters for adjacency matrix) ─────
block_names = ['diet', 'plasma_aa', 'urine_aa', 'aa_retention',
               'blood_biochemistry', 'body_composition']

blocks = {
    'diet':               existing(diet_cols),
    'plasma_aa':          existing(plasma_cols),
    'urine_aa':           existing(urine_cols),
    'aa_retention':       existing(retention_cols),
    'blood_biochemistry': existing(blood_cols),
    'body_composition':   existing(seca_cols),
}

for b, cols in blocks.items():
    print(f"  {b}: {len(cols)} indicators")

# ── Model 5 path adjacency matrix ────────────────────────────
# row = from, col = to
# order: diet, plasma_aa, urine_aa, aa_retention, blood_biochemistry, body_composition
adj = np.array([
    #diet  plas  urin  aret  bloo  body
    [  0,    1,    1,    0,    0,    0],  # diet
    [  0,    0,    1,    1,    0,    0],  # plasma_aa
    [  0,    0,    0,    1,    0,    0],  # urine_aa
    [  0,    0,    0,    0,    1,    0],  # aa_retention
    [  0,    0,    0,    0,    0,    1],  # blood_biochemistry
    [  0,    0,    0,    0,    0,    0],  # body_composition
], dtype=float)

# ── Prepare X: all manifest variables ────────────────────────────
all_manifest = [c for cols in blocks.values() for c in cols]
X = pls[all_manifest].copy()

# Mean imputation per column
for col in X.columns:
    m = X[col].mean()
    X[col] = X[col].fillna(m if pd.notna(m) else 0.0)

# Standardize
X_mean = X.mean()
X_std_dev = X.std().replace(0, 1)
X_z = ((X - X_mean) / X_std_dev).fillna(0.0)
n = len(X_z)
print(f"\n  Matrix: {n} obs x {len(all_manifest)} vars (mean-imputed + standardized)")

# ============================================================
# STEP 2: NIPALS PLS-PM
# ============================================================
print("\n" + "=" * 60)
print("STEP 2: NIPALS PLS-PM...")

np.random.seed(42)

# Initialize weights: 1/sqrt(p) for each block
weights = {b: np.ones(len(cols)) / np.sqrt(len(cols)) for b, cols in blocks.items()}

def compute_lv(weights):
    return {b: X_z[cols].values @ weights[b] for b, cols in blocks.items()}

prev_scores = compute_lv(weights)

for iteration in range(600):
    lv = compute_lv(weights)

    # Inner estimation: centroid scheme
    # inner_i = Σ_j sign(cor(LVi, LVj)) * LVj  for all j adjacent to i (either direction)
    inner = {}
    for i, bi in enumerate(block_names):
        iv = np.zeros(n)
        for j, bj in enumerate(block_names):
            if adj[i, j] > 0 or adj[j, i] > 0:
                c = np.corrcoef(lv[bi], lv[bj])[0, 1]
                iv += np.sign(c) * lv[bj]
        inner[bi] = iv

    # Update weights: Mode A
    new_weights = {}
    for b, cols in blocks.items():
        Xb = X_z[cols].values
        w = Xb.T @ inner[b] / n
        # Normalize: Var(LV) = 1
        lv_new = Xb @ w
        sd = np.std(lv_new)
        if sd > 1e-12:
            w /= sd
        new_weights[b] = w

    # Convergence: compare LV score vectors
    new_scores = compute_lv(new_weights)
    max_diff = max(
        np.max(np.abs(np.abs(new_scores[b]) - np.abs(prev_scores[b])))
        for b in block_names
    )
    weights = new_weights
    prev_scores = new_scores

    if max_diff < 1e-8 and iteration > 3:
        print(f"  Converged at iteration {iteration + 1}  (max_diff = {max_diff:.2e})")
        break
else:
    print(f"  WARNING: did not converge after 600 iterations")

# Final LV scores
lv = compute_lv(weights)

# Sign convention: dominant loading positive
for b, cols in blocks.items():
    lv_b = lv[b]
    l_tmp = [np.corrcoef(X_z[c].values, lv_b)[0, 1] for c in cols]
    idx = int(np.argmax(np.abs(l_tmp)))
    if l_tmp[idx] < 0:
        lv[b] = -lv_b
        weights[b] = -weights[b]

# ── Outer model ───────────────────────────────────────────────
loadings     = {}
communality  = {}
for b, cols in blocks.items():
    for col in cols:
        r = float(np.corrcoef(X_z[col].values, lv[b])[0, 1])
        loadings[col]    = r
        communality[col] = r ** 2

# ── Inner model: OLS path coefficients ───────────────────────
path_coefs   = {b: {b2: 0.0 for b2 in block_names} for b in block_names}
r_sq         = {b: 0.0 for b in block_names}
r_sq_adj     = {b: 0.0 for b in block_names}

for j, bj in enumerate(block_names):
    preds = [block_names[i] for i in range(len(block_names)) if adj[i, j] > 0]
    if not preds:
        continue
    Y    = lv[bj]
    Xin  = np.column_stack([np.ones(n)] + [lv[p] for p in preds])
    beta, _, _, _ = np.linalg.lstsq(Xin, Y, rcond=None)
    for k, p in enumerate(preds):
        path_coefs[p][bj] = float(beta[k + 1])
    Yhat  = Xin @ beta
    ss_r  = float(np.sum((Y - Yhat) ** 2))
    ss_t  = float(np.sum((Y - Y.mean()) ** 2))
    r2    = max(0.0, 1 - ss_r / ss_t) if ss_t > 0 else 0.0
    r_sq[bj] = r2
    kp = len(preds)
    r_sq_adj[bj] = float(max(0.0, 1 - (1 - r2) * (n - 1) / (n - kp - 1)))

block_communality = {b: float(np.mean([communality[c] for c in blocks[b]])) for b in block_names}
mean_redundancy   = {b: float(block_communality[b] * r_sq[b]) for b in block_names}
redundancy        = {}
for b, cols in blocks.items():
    for col in cols:
        redundancy[col] = float(communality[col] * r_sq[b])

outer_weights_flat = {col: float(weights[b][h])
                      for b, cols in blocks.items()
                      for h, col in enumerate(cols)}

lv_type = {bj: ('Exogenous' if not any(adj[i, j] > 0 for i in range(len(block_names))) else 'Endogenous')
           for j, bj in enumerate(block_names)}

# ── Save JSON ─────────────────────────────────────────────────
results = {
    'model': 'Model 5: Diet -> {Plasma,Urine} -> AA Ret -> Blood -> Body',
    'n_cases': n,
    'path_coefficients': path_coefs,
    'inner_summary': {
        'type': lv_type,
        'r_squared': r_sq,
        'r_squared_adj': r_sq_adj,
        'block_communality': block_communality,
        'mean_redundancy': mean_redundancy,
        'ave': block_communality.copy(),
    },
    'outer_model': {
        'weight': outer_weights_flat,
        'loading': loadings,
        'communality': communality,
        'redundancy': redundancy,
    },
}
json_path = os.path.join(OUTPUT_DIR, 'plspm_results.json')
with open(json_path, 'w') as f:
    json.dump(results, f, indent=2)
print(f"  Saved: {json_path}")

# ── Summary ───────────────────────────────────────────────────
path_structure = [
    ('diet',               'plasma_aa'),
    ('diet',               'urine_aa'),
    ('plasma_aa',          'urine_aa'),
    ('plasma_aa',          'aa_retention'),
    ('urine_aa',           'aa_retention'),
    ('aa_retention',       'blood_biochemistry'),
    ('blood_biochemistry', 'body_composition'),
]
print("\n  PATH COEFFICIENTS:")
for fr, to in path_structure:
    print(f"    {fr} → {to}: β = {path_coefs[fr][to]:+.4f}")

print("\n  R-SQUARED:")
for b in block_names:
    print(f"    {b}: R²={r_sq[b]:.4f}  (adj={r_sq_adj[b]:.4f})")

print("\n  TOP-5 LOADINGS PER BLOCK:")
for b, cols in blocks.items():
    top = sorted([(c, loadings[c]) for c in cols], key=lambda x: abs(x[1]), reverse=True)[:5]
    print(f"    {b}: " + "  ".join(f"{c[:20]}={v:+.3f}" for c, v in top))

# ============================================================
# STEP 3: DISPLAY NAME HELPER
# ============================================================

_DISP_MAP = {
    'BCAA_sum_log10': 'BCAA sum', 'EAA_sum_log10': 'EAA sum',
    'NEAA_sum_log10': 'NEAA sum', 'Total_AA_sum_log10': 'Total AA',
    'Aspartic acid': 'Asp acid', 'Glutamic acid': 'Glu acid',
    'Beta-alanine': 'β-Ala', 'Homoarginine': 'Homoarg.',
    'waist_circumference': 'Waist circ.', 'relative_fat_mass': 'Fat mass%',
    'fat_free_mass': 'FFM', 'body_mass': 'Body mass',
    'visceral_fat': 'Visceral fat', 'total_protein': 'Tot. protein',
    'uric_acid': 'Uric acid', 'PhaseAngle': 'Phase angle',
    'ECW_TBW': 'ECW/TBW', 'BIVA_R': 'BIVA-R', 'BIVA_Xc': 'BIVA-Xc',
    'non_hdl': 'Non-HDL', 'supp_RPI': 'supp_RPI',
    'supp_PPI': 'supp_PPI', 'supp_MIX': 'supp_MIX',
}

def display_name(col):
    name = col
    for suf in ('_plasma', '_urine'):
        if name.endswith(suf):
            name = name[:-len(suf)]
            break
    name = re.sub(r'_sum_log10$', ' sum', name)
    return _DISP_MAP.get(name, name)

# ============================================================
# STEP 4: FIG 13 — PATH DIAGRAM
# ============================================================
print("\n" + "=" * 60)
print("STEP 4: Drawing path diagram (fig13)...")

# Extract values from computed results
r_squared_plot = {b: r_sq[b] for b in block_names}

# GoF (endogenous blocks only)
endog_blocks = [b for b in block_names if lv_type[b] == 'Endogenous']
gof = float(np.sqrt(
    np.mean([block_communality[b] for b in endog_blocks]) *
    np.mean([r_sq[b] for b in endog_blocks])
))
print(f"  GoF = {gof:.4f}")

paths = [(fr, to, path_coefs[fr][to]) for fr, to in path_structure]

# ── Layout — Model 5 vertical chain (no manifests) ──────────
positions = {
    'diet':               (0.50, 0.90),
    'plasma_aa':          (0.25, 0.70),
    'urine_aa':           (0.75, 0.70),
    'aa_retention':       (0.50, 0.50),
    'blood_biochemistry': (0.50, 0.28),
    'body_composition':   (0.50, 0.08),
}
display_names_lv = {
    'diet':               'Diet\n(Supplement)',
    'plasma_aa':          'Plasma\nAmino Acids',
    'urine_aa':           'Urine\nAmino Acids',
    'aa_retention':       'AA Retention\nlog₁₀(Plasma/Urine)',
    'blood_biochemistry': 'Blood\nBiochemistry',
    'body_composition':   'Body\nComposition',
}
LV_COLORS = {
    'diet':               '#5E35B1',
    'plasma_aa':          '#EF5350',
    'urine_aa':           '#FFA726',
    'aa_retention':       '#26A69A',
    'blood_biochemistry': '#66BB6A',
    'body_composition':   '#42A5F5',
}

fig, ax = plt.subplots(figsize=(10, 18))
ax.set_xlim(-0.05, 1.05)
ax.set_ylim(-0.04, 1.04)
ax.set_aspect('equal')
ax.axis('off')

# ── Path arrows ───────────────────────────────────────────────
BOX_W, BOX_H = 0.18, 0.08
# AA Retention box is wider to fit subscript text
BOX_OVERRIDES = {'aa_retention': (0.24, 0.08)}

def box_edge(cx, cy, tx, ty):
    bw, bh = BOX_OVERRIDES.get(None, (BOX_W, BOX_H))  # dummy
    # find which LV we are computing from
    lv_at = next((k for k, v in positions.items() if v == (cx, cy)), None)
    bw, bh = BOX_OVERRIDES.get(lv_at, (BOX_W, BOX_H))
    dx, dy = tx - cx, ty - cy
    if abs(dx) < 1e-9 and abs(dy) < 1e-9:
        return cx, cy
    sx = bw / 2 / abs(dx) if abs(dx) > 1e-9 else 1e9
    sy = bh / 2 / abs(dy) if abs(dy) > 1e-9 else 1e9
    s = min(sx, sy)
    return cx + dx * s, cy + dy * s

for pred, dep, coef in paths:
    x1, y1 = positions[pred]
    x2, y2 = positions[dep]
    ex1, ey1 = box_edge(x1, y1, x2, y2)
    ex2, ey2 = box_edge(x2, y2, x1, y1)
    lw = 1.0 + abs(coef) * 6
    color = '#1565C0' if coef > 0 else '#C62828'
    alpha = 0.5 + min(abs(coef) * 1.5, 0.5)
    rad = 0.15 if (pred == 'plasma_aa' and dep == 'urine_aa') else 0.04
    style = f"Simple,tail_width={lw},head_width={lw * 2.5},head_length=6"
    arrow = FancyArrowPatch(
        (ex1, ey1), (ex2, ey2),
        arrowstyle=style, color=color, alpha=alpha,
        connectionstyle=f"arc3,rad={rad}", zorder=2)
    ax.add_patch(arrow)

    # β label at midpoint; offset left/right for plasma→retention and urine→retention
    mx, my = (ex1 + ex2) / 2, (ey1 + ey2) / 2
    x_offset = 0.0
    if pred == 'plasma_aa' and dep == 'aa_retention':
        x_offset = -0.07
    elif pred == 'urine_aa' and dep == 'aa_retention':
        x_offset = +0.07
    sig = ('***' if abs(coef) > 0.3 else '**' if abs(coef) > 0.2 else '*' if abs(coef) > 0.1 else '')
    ax.text(mx + x_offset, my, f'β={coef:+.3f}{sig}',
            ha='center', va='center', fontsize=9, fontweight='bold', color=color,
            bbox=dict(boxstyle='round,pad=0.25', facecolor='white', edgecolor=color, alpha=0.95),
            zorder=4,
            path_effects=[pe.withStroke(linewidth=2, foreground='white')])

# ── LV boxes ─────────────────────────────────────────────────
for lv_name, (cx, cy) in positions.items():
    color = LV_COLORS[lv_name]
    bw, bh = BOX_OVERRIDES.get(lv_name, (BOX_W, BOX_H))
    rect = FancyBboxPatch((cx - bw / 2, cy - bh / 2), bw, bh,
                           boxstyle="round,pad=0.012",
                           facecolor=color, edgecolor='white',
                           linewidth=2.5, alpha=0.92, zorder=5)
    ax.add_patch(rect)
    ax.text(cx, cy + 0.005, display_names_lv[lv_name],
            ha='center', va='center', fontsize=10, fontweight='bold',
            color='white', zorder=6)
    if lv_name in r_squared_plot and r_squared_plot[lv_name] > 0:
        r2 = r_squared_plot[lv_name]
        ry = cy - bh / 2 - 0.025
        ax.text(cx, ry, f'R² = {r2:.3f}',
                ha='center', va='top', fontsize=9, fontweight='bold', color=color, zorder=6,
                bbox=dict(boxstyle='round,pad=0.2', facecolor='white', edgecolor=color, alpha=0.8))

# ── GoF box ──────────────────────────────────────────────────
# (removed — GoF is shown in legend)

ax.text(0.5, 1.02,
        'PLS-PM',
        ha='center', va='bottom', fontsize=15, fontweight='bold',
        transform=ax.transAxes)

# Single centered legend below the diagram, 2 rows
legend_elements = [
    mpatches.Patch(facecolor='#1565C0', alpha=0.8, label='Positive path (β > 0)'),
    mpatches.Patch(facecolor='#C62828', alpha=0.8, label='Negative path (β < 0)'),
    mpatches.Patch(facecolor='white', edgecolor='none', label=f'GoF = {gof:.3f}'),
    mpatches.Patch(facecolor='white', edgecolor='none',
                   label='* |β|>0.10 ** |β|>0.20 *** |β|>0.30 | width ∝ |β|'),
]
ax.legend(handles=legend_elements, loc='upper center', fontsize=8,
          frameon=True, fancybox=False, shadow=False,
          bbox_to_anchor=(0.5, -0.01), ncol=2, borderaxespad=0,
          handlelength=1.2, handletextpad=0.5, columnspacing=1.0)

out13 = os.path.join(FIG_DIR, 'fig18_plspm_model5_path_diagram.png')
plt.savefig(out13, dpi=300, bbox_inches='tight')
plt.close()
print(f"  Saved: {out13}")

# ============================================================
# STEP 5: FIG 14 — OUTER LOADINGS (ALL INDICATORS)
# ============================================================
print("\nSTEP 5: Drawing outer loadings (fig14)...")

# Full sorted loadings per block
def all_loadings_sorted(b):
    cols = blocks[b]
    ranked = sorted(cols, key=lambda c: loadings[c])  # ascending so lowest left
    return [(display_name(c), loadings[c]) for c in ranked]

fig2, axes = plt.subplots(1, 5, figsize=(28, 14))
fig2.subplots_adjust(wspace=0.55)

for ax2, lv_name in zip(axes, block_names):
    ind_list = all_loadings_sorted(lv_name)
    names = [x[0] for x in ind_list]
    vals  = [x[1] for x in ind_list]
    color_main = LV_COLORS[lv_name]
    bar_colors = [color_main if v >= 0 else '#E53935' for v in vals]

    y_pos = range(len(names))
    ax2.barh(y_pos, vals, color=bar_colors, alpha=0.82, edgecolor='white', height=0.7)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(names, fontsize=7.5)
    ax2.set_xlim(-1.15, 1.15)
    ax2.axvline(0, color='black', linewidth=0.6)
    ax2.axvline( 0.7, color='grey', linewidth=0.5, linestyle='--', alpha=0.5)
    ax2.axvline(-0.7, color='grey', linewidth=0.5, linestyle='--', alpha=0.5)
    ax2.set_title(display_names_lv[lv_name].replace('\n', ' '),
                  fontweight='bold', color=color_main, fontsize=11, pad=8)
    ax2.set_xlabel('Loading', fontsize=9)
    ax2.grid(axis='x', alpha=0.25)

    # Value labels
    for i, v in enumerate(vals):
        offset = 0.03 * np.sign(v) if v != 0 else 0.03
        ax2.text(v + offset, i, f'{v:.3f}', va='center',
                 ha='left' if v >= 0 else 'right', fontsize=6.5, color='#333333')

fig2.suptitle('PLS-PM Model 5 Outer Model — All Indicator Loadings per Latent Variable  (full variable set)',
              fontsize=13, fontweight='bold', y=1.01)

out14 = os.path.join(FIG_DIR, 'fig18b_plspm_model5_outer_loadings.png')
plt.savefig(out14, dpi=300, bbox_inches='tight')
plt.close()
print(f"  Saved: {out14}")

print("\n" + "=" * 60)
print("DONE")
