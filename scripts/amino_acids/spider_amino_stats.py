#!/usr/bin/env python3
# Purpose: Generate amino-acid spider plots with statistical annotations.
# Usage: see README.md.

"""
Spider / radar chart – Δlog₁₀ amino acid profiles (week 8 − week 0)
Plasma vs Urine with statistical significance markers.

For each amino acid the log-fold-change from baseline to week 8 is computed
per participant–supplement pair.  A one-sample Wilcoxon signed-rank test then
tests whether the mean Δ is significantly different from zero (H₀: no change).

Significance legend (at spoke tips):
  ·   p < 0.1   (trend)       — grey
  *   p < 0.05               — orange
  **  p < 0.01               — red
  *** p < 0.001              — dark red
  no marker: p ≥ 0.1 (ns)

Layout
------
  Blue area / line  : plasma (Δ from baseline)
  Red area / line   : urine  (Δ from baseline)
  Dotted circle at r = offset → "no change" reference ring

Parameters (edit these)
-----------
SUPP_FILTER : None | 'WPC' | 'RPI' | 'PPI' | 'MIX'
SHOW_SEM    : bool – shade ±SEM band
"""

import os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

# ─────────────────────────────────────────────────────────────────────────────
# PARAMETERS
# ─────────────────────────────────────────────────────────────────────────────
SUPP_FILTER = None      # None | 'WPC' | 'RPI' | 'PPI' | 'MIX'
SHOW_SEM    = True

BASE = os.path.dirname(os.path.abspath(__file__))
TSV  = os.path.join(BASE, 'output_tsv')
OUT  = BASE

# ─────────────────────────────────────────────────────────────────────────────
# LOAD
# ─────────────────────────────────────────────────────────────────────────────
osocze = pd.read_csv(os.path.join(TSV, 'osocze__A_wide__log10.tsv'), sep='\t')
mocz   = pd.read_csv(os.path.join(TSV, 'mocz__A_wide__log10.tsv'),   sep='\t')
osocze.columns = osocze.columns.str.strip()
mocz.columns   = mocz.columns.str.strip()

if SUPP_FILTER:
    osocze = osocze[osocze['suplement'] == SUPP_FILTER]
    mocz   = mocz[mocz['suplement']     == SUPP_FILTER]

# ─────────────────────────────────────────────────────────────────────────────
# FUNCTIONAL GROUPS
# ─────────────────────────────────────────────────────────────────────────────
GROUPS = {
    'Aliphatic\n(non-polar)': {
        'color': '#43A047',
        'aas':   ['Glycine', 'Alanine', 'Valine', 'Leucine', 'Isoleucine', 'Proline'],
    },
    'Sulfur-\ncontaining': {
        'color': '#8BC34A',
        'aas':   ['Methionine'],
    },
    'Polar\nunchanged': {
        'color': '#1E88E5',
        'aas':   ['Serine', 'Threonine', 'Asparagine', 'Glutamine'],
    },
    'Aromatic': {
        'color': '#8E24AA',
        'aas':   ['Phenylalanine', 'Tyrosine', 'Tryptophan'],
    },
    'Basic (+)': {
        'color': '#E53935',
        'aas':   ['Lysine', 'Histidine', 'Arginine'],
    },
    'Acidic (−)': {
        'color': '#FB8C00',
        'aas':   ['Aspartic acid', 'Glutamic acid'],
    },
    'Non-standard': {
        'color': '#546E7A',
        'aas':   ['Sarcosine', 'Beta-alanine', 'Ornithine', 'Citrulline',
                  'Homoarginine', 'GABA', 'Taurine'],
    },
}

ordered_aas = [aa for gdata in GROUPS.values() for aa in gdata['aas']]
aa_color    = {aa: gdata['color']
               for gdata in GROUPS.values() for aa in gdata['aas']}
N = len(ordered_aas)

# ─────────────────────────────────────────────────────────────────────────────
# COMPUTE Δlog₁₀ = week8 − week0  (per participant × supplement)
# ─────────────────────────────────────────────────────────────────────────────
def compute_delta8(df):
    """Return a DataFrame of (week8 - week0) log10 differences per participant."""
    w0 = df[df['czas'] == 0.0].set_index(['uczestnik', 'suplement'])[ordered_aas]
    w8 = df[df['czas'] == 8.0].set_index(['uczestnik', 'suplement'])[ordered_aas]
    common = w0.index.intersection(w8.index)
    return (w8.loc[common] - w0.loc[common]).reset_index()

o_delta = compute_delta8(osocze)
m_delta = compute_delta8(mocz)

# ─────────────────────────────────────────────────────────────────────────────
# STATISTICS: one-sample Wilcoxon (Δ ≠ 0?)
# ─────────────────────────────────────────────────────────────────────────────
def sig_label(p):
    if p < 0.001: return '***'
    if p < 0.01:  return '**'
    if p < 0.05:  return '*'
    if p < 0.1:   return '·'
    return ''

def one_sample_wilcoxon(series):
    vals = series.dropna().values
    if len(vals) < 5 or np.all(vals == 0):
        return np.nan
    try:
        _, p = wilcoxon(vals)
        return p
    except Exception:
        return np.nan

o_pvals = {aa: one_sample_wilcoxon(o_delta[aa]) for aa in ordered_aas}
m_pvals = {aa: one_sample_wilcoxon(m_delta[aa]) for aa in ordered_aas}
o_labels = {aa: sig_label(o_pvals[aa]) for aa in ordered_aas}
m_labels = {aa: sig_label(m_pvals[aa]) for aa in ordered_aas}

# ─────────────────────────────────────────────────────────────────────────────
# MEANS ± SEM  (of Δ)
# ─────────────────────────────────────────────────────────────────────────────
o_mean = o_delta[ordered_aas].mean().values
m_mean = m_delta[ordered_aas].mean().values
o_sem  = o_delta[ordered_aas].sem().values
m_sem  = m_delta[ordered_aas].sem().values

# shift so all radii ≥ 0;  offset ring = "no change"
offset = max(0.0, -min(o_mean.min(), m_mean.min())) + 0.05
o_vals = o_mean + offset
m_vals = m_mean + offset
o_hi, o_lo = o_vals + o_sem, np.clip(o_vals - o_sem, 0, None)
m_hi, m_lo = m_vals + m_sem, np.clip(m_vals - m_sem, 0, None)

# ─────────────────────────────────────────────────────────────────────────────
# ANGLES
# ─────────────────────────────────────────────────────────────────────────────
angles = np.linspace(0, 2 * np.pi, N, endpoint=False)
half   = (angles[1] - angles[0]) / 2

def _close(arr): return np.append(arr, arr[0])

a_plot = _close(angles)
o_plot = _close(o_vals)
m_plot = _close(m_vals)
o_hi_p = _close(o_hi);  o_lo_p = _close(o_lo)
m_hi_p = _close(m_hi);  m_lo_p = _close(m_lo)

# ─────────────────────────────────────────────────────────────────────────────
# FIGURE
# ─────────────────────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(14, 14), subplot_kw=dict(polar=True))
ax.set_theta_offset(np.pi / 2)
ax.set_theta_direction(-1)

r_max = max(o_vals.max(), m_vals.max())

# --- functional group background sectors ---
start = 0
for gdata in GROUPS.values():
    n_aa  = len(gdata['aas'])
    a_s   = angles[start] - half
    a_e   = angles[start + n_aa - 1] + half
    theta = np.linspace(a_s, a_e, max(4, n_aa * 14))
    ax.fill_between(theta, 0, r_max * 0.84,
                    color=gdata['color'], alpha=0.08, zorder=0, linewidth=0)
    start += n_aa

# --- "no change" reference ring (at r = offset) ---
theta_ring = np.linspace(0, 2 * np.pi, 300)
ax.plot(theta_ring, np.full(300, offset),
        color='#444', lw=1.1, ls='--', alpha=0.55, zorder=1)

# --- SEM bands ---
if SHOW_SEM:
    ax.fill_between(a_plot, o_lo_p, o_hi_p,
                    color='#1565C0', alpha=0.20, zorder=2, linewidth=0)
    ax.fill_between(a_plot, m_lo_p, m_hi_p,
                    color='#C62828', alpha=0.20, zorder=2, linewidth=0)

# --- profile lines ---
ax.plot(a_plot, o_plot, color='#0D47A1', lw=2.2, zorder=4)
ax.fill(a_plot, o_plot, color='#1565C0', alpha=0.22, zorder=3)
ax.scatter(angles, o_vals, s=32, color='#0D47A1', zorder=5)

ax.plot(a_plot, m_plot, color='#B71C1C', lw=2.2, zorder=4)
ax.fill(a_plot, m_plot, color='#C62828', alpha=0.22, zorder=3)
ax.scatter(angles, m_vals, s=32, color='#B71C1C', zorder=5)

# --- axis tick labels ---
ax.set_xticks(angles)
ax.set_xticklabels(ordered_aas, fontsize=13)
for lbl, aa in zip(ax.get_xticklabels(), ordered_aas):
    lbl.set_color(aa_color[aa])
    lbl.set_fontweight('bold')

# --- radial ticks back to Δlog₁₀ scale ---
r_ticks = np.array(ax.get_yticks())
r_ticks = r_ticks[(r_ticks > 0) & (r_ticks <= r_max * 1.05)]
ax.set_yticks(r_ticks)
ax.set_yticklabels([f'{v - offset:+.2f}' for v in r_ticks],
                   fontsize=11, color='#555')
ax.set_rlabel_position(180 / N)

# ─────────────────────────────────────────────────────────────────────────────
# SIGNIFICANCE MARKERS
# Two "tracks" per spoke: plasma (inner) and urine (outer)
# ─────────────────────────────────────────────────────────────────────────────
r_inner = r_max * 1.06   # plasma marker radius
r_outer = r_max * 1.16   # urine  marker radius

def marker_style(p):
    if p is None or np.isnan(p):
        return None, None, None
    if p < 0.001:  return '***', '#7F0000', '#B71C1C'
    if p < 0.01:   return '**',  '#B71C1C', '#E53935'
    if p < 0.05:   return '*',   '#E64A19', '#FF7043'
    if p < 0.1:    return '·',   '#616161', '#9E9E9E'
    return None, None, None

for i, aa in enumerate(ordered_aas):
    ang = angles[i]
    # plasma
    lbl, fc, ec = marker_style(o_pvals[aa])
    if lbl:
        ax.text(ang, r_inner, lbl, ha='center', va='center',
                fontsize=14, fontweight='bold', color=fc,
                bbox=dict(boxstyle='round,pad=0.12', facecolor='#EBF5FB',
                          edgecolor=ec, linewidth=0.9, alpha=0.92), zorder=8)
    # urine
    lbl, fc, ec = marker_style(m_pvals[aa])
    if lbl:
        ax.text(ang, r_outer, lbl, ha='center', va='center',
                fontsize=14, fontweight='bold', color=fc,
                bbox=dict(boxstyle='round,pad=0.12', facecolor='#FDEDEC',
                          edgecolor=ec, linewidth=0.9, alpha=0.92), zorder=8)

# ─────────────────────────────────────────────────────────────────────────────
# TITLE
# ─────────────────────────────────────────────────────────────────────────────
supp_str = SUPP_FILTER if SUPP_FILTER else 'all supplements'
ax.set_title(
    f'Amino acid log-fold-change — plasma vs urine\n'
    f'Δlog₁₀ (week 8 − week 0) · {supp_str}\n'
    f'dashed ring = no change · markers: one-sample Wilcoxon vs 0',
    fontsize=16, fontweight='bold', pad=28)

# ─────────────────────────────────────────────────────────────────────────────
# LEGENDS
# ─────────────────────────────────────────────────────────────────────────────
sample_handles = [
    Patch(facecolor='#1565C0', alpha=0.55, label='Plasma (Δlog₁₀)'),
    Patch(facecolor='#C62828', alpha=0.55, label='Urine (Δlog₁₀)'),
    Line2D([0],[0], color='#444', lw=1.2, ls='--', label='No change (Δ = 0)'),
]
group_handles = [
    Patch(facecolor=gdata['color'], alpha=0.75,
          label=gname.replace('\n', ' '))
    for gname, gdata in GROUPS.items()
]
sig_handles = [
    Patch(facecolor='#B71C1C', label='*** p < 0.001'),
    Patch(facecolor='#E53935', label='**  p < 0.01'),
    Patch(facecolor='#FF7043', label='*    p < 0.05'),
    Patch(facecolor='#9E9E9E', label='·    p < 0.1 (trend)'),
]
track_handles = [
    Patch(facecolor='#EBF5FB', edgecolor='#1565C0', label='inner ring = plasma'),
    Patch(facecolor='#FDEDEC', edgecolor='#C62828', label='outer ring = urine'),
]

# All three legends stacked below the chart (left / centre / right columns)
fig.subplots_adjust(bottom=0.18)

leg1 = fig.legend(handles=sample_handles,
                  loc='lower center', bbox_to_anchor=(0.18, 0.00),
                  title='Sample type', framealpha=0.93, fontsize=13,
                  title_fontsize=13)
leg2 = fig.legend(handles=sig_handles + track_handles,
                  loc='lower center', bbox_to_anchor=(0.50, 0.00),
                  title='Significance (one-sample Wilcoxon vs Δ=0)',
                  framealpha=0.93, fontsize=13, title_fontsize=13,
                  ncol=2)
leg3 = fig.legend(handles=group_handles,
                  loc='lower center', bbox_to_anchor=(0.82, 0.00),
                  title='Functional group', framealpha=0.93, fontsize=13,
                  title_fontsize=13)

out_path = os.path.join(OUT, 'spider_amino_stats.png')
plt.savefig(out_path, dpi=200, bbox_inches='tight')
print(f'Saved → {out_path}')
print()
print(f'{"Amino acid":<22} {"p plasma":>10} {"sig":>4}   {"p urine":>10} {"sig":>4}')
print('-' * 58)
for aa in ordered_aas:
    op = o_pvals[aa];  mp = m_pvals[aa]
    os_ = o_labels[aa]; ms_ = m_labels[aa]
    ps = f'{op:.4f}' if not np.isnan(op) else '   n/a'
    ms2 = f'{mp:.4f}' if not np.isnan(mp) else '   n/a'
    print(f'  {aa:<20} {ps:>10} {os_:>4}   {ms2:>10} {ms_:>4}')
