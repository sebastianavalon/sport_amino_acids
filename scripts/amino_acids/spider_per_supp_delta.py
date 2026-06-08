#!/usr/bin/env python3
# Purpose: Generate supplement-specific delta spider plots.
# Usage: see README.md.

"""
4 wykresy pajęczynowe Δlog₁₀ (tydzień 8 − tydzień 0):
  spider_{SUPP}_delta.png
  — dla każdego suplementu osobno,
    osocze (niebieski) i mocz (czerwony) na jednym radarze,
    znaczniki istotności testu Wilcoxona (jeden próbka vs 0).
"""

import os, numpy as np, pandas as pd
from scipy.stats import wilcoxon
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

SHOW_SEM    = True
SUPPLEMENTS = ['WPC', 'RPI', 'PPI', 'MIX']

BASE = os.path.dirname(os.path.abspath(__file__))
TSV  = os.path.join(BASE, 'output_tsv')
os.makedirs(os.path.join(BASE, 'figures_supp'), exist_ok=True)
OUT  = os.path.join(BASE, 'figures_supp')

# ── Grupy funkcyjne ──────────────────────────────────────────────────────────
GROUPS = {
    'Aliphatic\n(non-polar)': {'color': '#43A047',
        'aas': ['Glycine','Alanine','Valine','Leucine','Isoleucine','Proline']},
    'Sulfur-\ncontaining':    {'color': '#8BC34A',
        'aas': ['Methionine']},
    'Polar\nunchanged':       {'color': '#1E88E5',
        'aas': ['Serine','Threonine','Asparagine','Glutamine']},
    'Aromatic':               {'color': '#8E24AA',
        'aas': ['Phenylalanine','Tyrosine','Tryptophan']},
    'Basic (+)':              {'color': '#E53935',
        'aas': ['Lysine','Histidine','Arginine']},
    'Acidic (\u2212)':        {'color': '#FB8C00',
        'aas': ['Aspartic acid','Glutamic acid']},
    'Non-standard':           {'color': '#546E7A',
        'aas': ['Sarcosine','Beta-alanine','Ornithine','Citrulline',
                'Homoarginine','GABA','Taurine']},
}
ordered_aas = [aa for g in GROUPS.values() for aa in g['aas']]
aa_color    = {aa: g['color'] for g in GROUPS.values() for aa in g['aas']}
N = len(ordered_aas)

angles = np.linspace(0, 2 * np.pi, N, endpoint=False)
half   = (angles[1] - angles[0]) / 2
_close = lambda a: np.append(a, a[0])

# ── Statystyki ───────────────────────────────────────────────────────────────
def sig_label(p):
    if p is None or (isinstance(p, float) and np.isnan(p)): return ''
    if p < 0.001: return '***'
    if p < 0.01:  return '**'
    if p < 0.05:  return '*'
    if p < 0.1:   return '\u00b7'
    return ''

def one_sample_wilcoxon(series):
    vals = series.dropna().values
    if len(vals) < 5 or np.all(vals == 0): return np.nan
    try:
        _, p = wilcoxon(vals); return p
    except Exception: return np.nan

def compute_delta(df, supp, week):
    sub = df[df['suplement'] == supp]
    w0  = sub[sub['czas'] == 0.0].set_index(['uczestnik'])[ordered_aas]
    wk  = sub[sub['czas'] == float(week)].set_index(['uczestnik'])[ordered_aas]
    common = w0.index.intersection(wk.index)
    return (wk.loc[common] - w0.loc[common])

def marker_style(p):
    if p is None or np.isnan(p): return None, None, None
    if p < 0.001: return '***', '#7F0000', '#B71C1C'
    if p < 0.01:  return '**',  '#B71C1C', '#E53935'
    if p < 0.05:  return '*',   '#E64A19', '#FF7043'
    if p < 0.1:   return '\u00b7', '#616161', '#9E9E9E'
    return None, None, None

# ── Funkcja rysująca jeden radar Δ ──────────────────────────────────────────
def draw_delta(o_delta, m_delta, supp, out_path, week=8):
    n_o = len(o_delta)
    n_m = len(m_delta)

    o_pvals = {aa: one_sample_wilcoxon(o_delta[aa]) for aa in ordered_aas}
    m_pvals = {aa: one_sample_wilcoxon(m_delta[aa]) for aa in ordered_aas}

    o_mean = o_delta[ordered_aas].mean().values
    m_mean = m_delta[ordered_aas].mean().values
    o_sem  = o_delta[ordered_aas].sem().values
    m_sem  = m_delta[ordered_aas].sem().values

    offset  = max(0.0, -min(o_mean.min(), m_mean.min())) + 0.05
    o_vals  = o_mean + offset
    m_vals  = m_mean + offset
    o_hi, o_lo = o_vals + o_sem, np.clip(o_vals - o_sem, 0, None)
    m_hi, m_lo = m_vals + m_sem, np.clip(m_vals - m_sem, 0, None)

    r_max = max(o_vals.max(), m_vals.max())

    fig, ax = plt.subplots(figsize=(14, 14), subplot_kw=dict(polar=True))
    ax.set_theta_offset(np.pi / 2)
    ax.set_theta_direction(-1)

    # sektory tła
    start = 0
    for gdata in GROUPS.values():
        n_aa  = len(gdata['aas'])
        theta = np.linspace(angles[start] - half,
                            angles[start + n_aa - 1] + half,
                            max(4, n_aa * 14))
        ax.fill_between(theta, 0, r_max * 0.84,
                        color=gdata['color'], alpha=0.08, zorder=0, linewidth=0)
        start += n_aa

    # linia referencyjna Δ=0
    ax.plot(np.linspace(0, 2*np.pi, 300), np.full(300, offset),
            color='#444', lw=1.1, ls='--', alpha=0.55, zorder=1)

    # pasma SEM
    if SHOW_SEM:
        ax.fill_between(_close(angles), _close(o_lo), _close(o_hi),
                        color='#1565C0', alpha=0.20, zorder=2, linewidth=0)
        ax.fill_between(_close(angles), _close(m_lo), _close(m_hi),
                        color='#C62828', alpha=0.20, zorder=2, linewidth=0)

    # linie profili
    ax.plot(_close(angles), _close(o_vals), color='#0D47A1', lw=2.2, zorder=4)
    ax.fill(_close(angles), _close(o_vals), color='#1565C0', alpha=0.22, zorder=3)
    ax.scatter(angles, o_vals, s=32, color='#0D47A1', zorder=5)

    ax.plot(_close(angles), _close(m_vals), color='#B71C1C', lw=2.2, zorder=4)
    ax.fill(_close(angles), _close(m_vals), color='#C62828', alpha=0.22, zorder=3)
    ax.scatter(angles, m_vals, s=32, color='#B71C1C', zorder=5)

    # etykiety osi
    ax.set_xticks(angles)
    ax.set_xticklabels(ordered_aas, fontsize=13)
    for lbl, aa in zip(ax.get_xticklabels(), ordered_aas):
        lbl.set_color(aa_color[aa])
        lbl.set_fontweight('bold')

    r_ticks = np.array(ax.get_yticks())
    r_ticks = r_ticks[(r_ticks > 0) & (r_ticks <= r_max * 1.05)]
    ax.set_yticks(r_ticks)
    ax.set_yticklabels([f'{v - offset:+.2f}' for v in r_ticks],
                       fontsize=11, color='#555')
    ax.set_rlabel_position(180 / N)

    # znaczniki istotności
    r_inner = r_max * 1.06
    r_outer = r_max * 1.16
    for i, aa in enumerate(ordered_aas):
        ang = angles[i]
        lbl, fc, ec = marker_style(o_pvals[aa])
        if lbl:
            ax.text(ang, r_inner, lbl, ha='center', va='center',
                    fontsize=14, fontweight='bold', color=fc,
                    bbox=dict(boxstyle='round,pad=0.12', facecolor='#EBF5FB',
                              edgecolor=ec, lw=0.9, alpha=0.92), zorder=8)
        lbl, fc, ec = marker_style(m_pvals[aa])
        if lbl:
            ax.text(ang, r_outer, lbl, ha='center', va='center',
                    fontsize=14, fontweight='bold', color=fc,
                    bbox=dict(boxstyle='round,pad=0.12', facecolor='#FDEDEC',
                              edgecolor=ec, lw=0.9, alpha=0.92), zorder=8)

    ax.set_title(
        f'Amino acid log-fold-change \u2014 {supp}\n'
        f'\u0394log\u2081\u2080 (week\u00a0{week} \u2212 week\u00a00) '
        f'\u00b7 plasma (n={n_o}) vs urine (n={n_m})\n'
        f'dashed ring = no change \u00b7 markers: one-sample Wilcoxon vs 0',
        fontsize=16, fontweight='bold', pad=28)

    # legendy
    sample_handles = [
        Patch(facecolor='#1565C0', alpha=0.55, label='Plasma (\u0394log\u2081\u2080)'),
        Patch(facecolor='#C62828', alpha=0.55, label='Urine (\u0394log\u2081\u2080)'),
        Line2D([0],[0], color='#444', lw=1.2, ls='--', label='No change (\u0394\u00a0=\u00a00)'),
    ]
    sig_handles = [
        Patch(facecolor='#B71C1C', label='*** p < 0.001'),
        Patch(facecolor='#E53935', label='**  p < 0.01'),
        Patch(facecolor='#FF7043', label='*    p < 0.05'),
        Patch(facecolor='#9E9E9E', label='\u00b7    p < 0.1 (trend)'),
        Patch(facecolor='#EBF5FB', edgecolor='#1565C0', label='inner ring = plasma'),
        Patch(facecolor='#FDEDEC', edgecolor='#C62828', label='outer ring = urine'),
    ]
    group_handles = [
        Patch(facecolor=g['color'], alpha=0.75, label=name.replace('\n',' '))
        for name, g in GROUPS.items()
    ]

    fig.subplots_adjust(bottom=0.18)
    fig.legend(handles=sample_handles, loc='lower center',
               bbox_to_anchor=(0.18, 0.00), title='Sample type',
               framealpha=0.93, fontsize=13, title_fontsize=13)
    fig.legend(handles=sig_handles, loc='lower center',
               bbox_to_anchor=(0.50, 0.00),
               title='Significance (one-sample Wilcoxon vs \u0394=0)',
               framealpha=0.93, fontsize=13, title_fontsize=13, ncol=2)
    fig.legend(handles=group_handles, loc='lower center',
               bbox_to_anchor=(0.82, 0.00), title='Functional group',
               framealpha=0.93, fontsize=13, title_fontsize=13)

    plt.savefig(out_path, dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f'  Saved → {out_path}')

# ── Wczytaj i rysuj ──────────────────────────────────────────────────────────
osocze = pd.read_csv(os.path.join(TSV,'osocze__A_wide__log10.tsv'), sep='\t')
mocz   = pd.read_csv(os.path.join(TSV,'mocz__A_wide__log10.tsv'),   sep='\t')
osocze.columns = osocze.columns.str.strip()
mocz.columns   = mocz.columns.str.strip()

for supp in SUPPLEMENTS:
    for week in [4, 8]:
        print(f'\n--- {supp} \u0394{week} ---')
        o_d = compute_delta(osocze, supp, week)
        m_d = compute_delta(mocz,   supp, week)
        if len(o_d) == 0 or len(m_d) == 0:
            print(f'  SKIP: brak par dla {supp} week {week}')
            continue
        draw_delta(o_d, m_d, supp,
                   os.path.join(OUT, f'spider_{supp}_delta{week}.png'),
                   week=week)

print('\nGotowe.')
