#!/usr/bin/env python3
# Purpose: Generate amino-acid spider plots.
# Usage: see README.md.

"""
Spider / radar chart – log₁₀ amino acid profiles
Osocze (plasma) vs Mocz (urine), z podziałem na biochemiczne grupy funkcyjne.

Parametry (można zmienić poniżej):
  WEEK_FILTER  – None (wszystkie tygodnie) | 0 | 4 | 8
  SUPP_FILTER  – None (wszystkie) | 'WPC' | 'RPI' | 'PPI' | 'MIX'
  SHOW_SEM     – True = zaznacz pasmo ±SEM
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

# ─────────────────────────────────────────────────────────────────────────────
# USTAWIENIA
# ─────────────────────────────────────────────────────────────────────────────
WEEK_FILTER = None      # None | 0 | 4 | 8
SUPP_FILTER = None      # None | 'WPC' | 'RPI' | 'PPI' | 'MIX'
SHOW_SEM    = True      # zaznacz pasmo ±SEM

BASE = os.path.dirname(os.path.abspath(__file__))
TSV  = os.path.join(BASE, 'output_tsv')
OUT  = BASE

# ─────────────────────────────────────────────────────────────────────────────
# WCZYTAJ DANE
# ─────────────────────────────────────────────────────────────────────────────
osocze = pd.read_csv(os.path.join(TSV, 'osocze__A_wide__log10.tsv'), sep='\t')
mocz   = pd.read_csv(os.path.join(TSV, 'mocz__A_wide__log10.tsv'),   sep='\t')
osocze.columns = osocze.columns.str.strip()
mocz.columns   = mocz.columns.str.strip()

META = ['uczestnik', 'czas', 'suplement']

if WEEK_FILTER is not None:
    osocze = osocze[osocze['czas'] == float(WEEK_FILTER)]
    mocz   = mocz[mocz['czas']     == float(WEEK_FILTER)]
if SUPP_FILTER is not None:
    osocze = osocze[osocze['suplement'] == SUPP_FILTER]
    mocz   = mocz[mocz['suplement']     == SUPP_FILTER]

# ─────────────────────────────────────────────────────────────────────────────
# BIOCHEMICZNE GRUPY FUNKCYJNE (kolejność → sąsiednie sektory na radarze)
# ─────────────────────────────────────────────────────────────────────────────
GROUPS = {
    'Aliphatic\n(non-polar)': {
        'color': '#43A047',
        'aas':   ['Glycine', 'Alanine', 'Valine', 'Leucine', 'Isoleucine', 'Proline'],
    },
    'Sulfur-containing': {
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
aa_color     = {aa: gdata['color']
                for gdata in GROUPS.values() for aa in gdata['aas']}
N = len(ordered_aas)

# ─────────────────────────────────────────────────────────────────────────────
# STATYSTYKI: MEAN ± SEM
# ─────────────────────────────────────────────────────────────────────────────
o_mean = osocze[ordered_aas].mean().values
m_mean = mocz[ordered_aas].mean().values
o_sem  = osocze[ordered_aas].sem().values
m_sem  = mocz[ordered_aas].sem().values

# Przesunięcie: radar wymaga r ≥ 0, zachowujemy skalę log₁₀
offset    = max(0.0, -min(o_mean.min(), m_mean.min())) + 0.1
o_vals    = o_mean + offset
m_vals    = m_mean + offset
o_hi, o_lo = o_vals + o_sem, np.clip(o_vals - o_sem, 0, None)
m_hi, m_lo = m_vals + m_sem, np.clip(m_vals - m_sem, 0, None)

# ─────────────────────────────────────────────────────────────────────────────
# KĄTY
# ─────────────────────────────────────────────────────────────────────────────
angles  = np.linspace(0, 2 * np.pi, N, endpoint=False)
half    = (angles[1] - angles[0]) / 2          # połowa kroku

def _close(arr):
    return np.append(arr, arr[0])

a_plot  = _close(angles)
o_plot  = _close(o_vals)
m_plot  = _close(m_vals)
o_hi_p  = _close(o_hi);  o_lo_p = _close(o_lo)
m_hi_p  = _close(m_hi);  m_lo_p = _close(m_lo)

# ─────────────────────────────────────────────────────────────────────────────
# RYSUNEK
# ─────────────────────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(13, 13), subplot_kw=dict(polar=True))
ax.set_theta_offset(np.pi / 2)    # start u góry
ax.set_theta_direction(-1)         # zgodnie z ruchem wskazówek zegara

# --- sektory tła (delikatne kolorowe tło dla każdej grupy) ---
r_bg   = (o_vals.max() + m_vals.max()) * 0.82   # promień zewnętrznej granicy tła
start  = 0
for gdata in GROUPS.values():
    n_aa  = len(gdata['aas'])
    a_s   = angles[start] - half
    a_e   = angles[start + n_aa - 1] + half
    theta = np.linspace(a_s, a_e, max(4, n_aa * 12))
    ax.fill_between(theta, 0, r_bg,
                    color=gdata['color'], alpha=0.08, zorder=0, linewidth=0)
    start += n_aa

# --- pasmo SEM ---
if SHOW_SEM:
    ax.fill_between(a_plot, o_lo_p, o_hi_p,
                    color='#1565C0', alpha=0.18, zorder=2, linewidth=0)
    ax.fill_between(a_plot, m_lo_p, m_hi_p,
                    color='#C62828', alpha=0.18, zorder=2, linewidth=0)

# --- krzywe osocze / mocz ---
ax.plot(a_plot, o_plot, color='#0D47A1', lw=2.2, zorder=4)
ax.fill(a_plot, o_plot, color='#1565C0', alpha=0.22, zorder=3)
ax.scatter(angles, o_vals, s=28, color='#0D47A1', zorder=5)

ax.plot(a_plot, m_plot, color='#B71C1C', lw=2.2, zorder=4)
ax.fill(a_plot, m_plot, color='#C62828', alpha=0.22, zorder=3)
ax.scatter(angles, m_vals, s=28, color='#B71C1C', zorder=5)

# --- etykiety osi z kolorowaniem grup ---
ax.set_xticks(angles)
ax.set_xticklabels(ordered_aas, fontsize=13)
for lbl, aa in zip(ax.get_xticklabels(), ordered_aas):
    lbl.set_color(aa_color[aa])
    lbl.set_fontweight('bold')

# --- etykiety promieniowe – z powrotem na skalę log₁₀ ---
r_ticks = np.array(ax.get_yticks())
r_ticks = r_ticks[r_ticks > 0]
ax.set_yticks(r_ticks)
ax.set_yticklabels([f'{v - offset:.1f}' for v in r_ticks], fontsize=11, color='#555')
ax.set_rlabel_position(180 / N)    # etykiety poza pierwszą osią

# --- tytuł ---
week_str = f'week {int(WEEK_FILTER)}' if WEEK_FILTER is not None else 'all time points (mean)'
supp_str = SUPP_FILTER if SUPP_FILTER else 'all supplements'
ax.set_title(
    f'Amino acid profile — plasma vs urine\n'
    f'log\u2081\u2080 concentration \u00b7 {week_str} \u00b7 {supp_str}',
    fontsize=17, fontweight='bold', pad=26)

# --- legendy ---
sample_handles = [
    Patch(facecolor='#1565C0', alpha=0.55, label='Plasma'),
    Patch(facecolor='#C62828', alpha=0.55, label='Urine'),
]
group_handles = [
    Patch(facecolor=gdata['color'], alpha=0.75,
          label=gname.replace('\n', ' '))
    for gname, gdata in GROUPS.items()
]

leg1 = ax.legend(handles=sample_handles,
                 loc='lower right', bbox_to_anchor=(1.38, 0.22),
                 title='Sample type', framealpha=0.92, fontsize=13,
                 title_fontsize=13)
leg2 = ax.legend(handles=group_handles,
                 loc='lower right', bbox_to_anchor=(1.38, -0.12),
                 title='Functional group', framealpha=0.92, fontsize=13,
                 title_fontsize=13)
ax.add_artist(leg1)

plt.tight_layout()
out_path = os.path.join(OUT, 'spider_amino.png')
plt.savefig(out_path, dpi=200, bbox_inches='tight')
print(f'Zapisano → {out_path}')
