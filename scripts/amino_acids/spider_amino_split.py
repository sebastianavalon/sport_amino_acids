#!/usr/bin/env python3
# Purpose: Generate split amino-acid spider plots.
# Usage: see README.md.

"""
Dwa oddzielne wykresy pajęczynowe log₁₀:
  spider_osocze.png  – profil aminokwasów w osoczu  (tygodnie 0 / 4 / 8)
  spider_mocz.png    – profil aminokwasów w moczu   (tygodnie 0 / 4 / 8)

Każdy tydzień = osobna linia; pasma ±SEM przy SHOW_SEM=True.
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

SHOW_SEM    = True
SUPP_FILTER = None      # None | 'WPC' | 'RPI' | 'PPI' | 'MIX'

BASE = os.path.dirname(os.path.abspath(__file__))
TSV  = os.path.join(BASE, 'output_tsv')

# ─────────────────────────────────────────────────────────────────────────────
# GRUPY FUNKCYJNE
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

# Kolory i style dla tygodni
WEEK_STYLES = {
    0: {'color': '#1565C0', 'lw': 2.0, 'ls': '-',  'label': 'Week 0 (baseline)'},
    4: {'color': '#00897B', 'lw': 2.0, 'ls': '--', 'label': 'Week 4'},
    8: {'color': '#C62828', 'lw': 2.2, 'ls': '-',  'label': 'Week 8'},
}

angles = np.linspace(0, 2 * np.pi, N, endpoint=False)
half   = (angles[1] - angles[0]) / 2

def _close(arr):
    return np.append(arr, arr[0])

# ─────────────────────────────────────────────────────────────────────────────
# FUNKCJA: jeden wykres pajęczynowy dla danej matrycy
# ─────────────────────────────────────────────────────────────────────────────
def draw_spider(df, matrix_label, matrix_color_base, out_path):
    """
    df             – ramka danych log₁₀ (zawiera kolumnę 'czas')
    matrix_label   – 'Plasma' lub 'Urine'
    matrix_color_base – kolor bazowy (#hex) dla ewentualnego motywu
    out_path       – ścieżka do zapisu PNG
    """
    # zbierz mean ± sem dla każdego tygodnia
    weeks = sorted(df['czas'].dropna().unique())
    week_data = {}
    for w in [0, 4, 8]:
        sub = df[df['czas'] == float(w)][ordered_aas]
        if sub.empty:
            continue
        mean_ = sub.mean().values
        sem_  = sub.sem().values
        week_data[int(w)] = {'mean': mean_, 'sem': sem_}

    # wspólny offset (r ≥ 0) — wyznaczony ze wszystkich tygodni
    all_means = np.concatenate([v['mean'] for v in week_data.values()])
    offset = max(0.0, -all_means.min()) + 0.1

    fig, ax = plt.subplots(figsize=(12, 12), subplot_kw=dict(polar=True))
    ax.set_theta_offset(np.pi / 2)
    ax.set_theta_direction(-1)

    r_bg = (all_means.max() + offset) * 0.85

    # --- sektory tła ---
    start = 0
    for gdata in GROUPS.values():
        n_aa = len(gdata['aas'])
        a_s  = angles[start] - half
        a_e  = angles[start + n_aa - 1] + half
        theta = np.linspace(a_s, a_e, max(4, n_aa * 12))
        ax.fill_between(theta, 0, r_bg,
                        color=gdata['color'], alpha=0.09, zorder=0, linewidth=0)
        start += n_aa

    # --- linie tygodni ---
    for w, style in WEEK_STYLES.items():
        if w not in week_data:
            continue
        vals = week_data[w]['mean'] + offset
        sem  = week_data[w]['sem']
        hi   = vals + sem
        lo   = np.clip(vals - sem, 0, None)

        v_plot  = _close(vals)
        hi_plot = _close(hi)
        lo_plot = _close(lo)
        a_plot  = _close(angles)

        if SHOW_SEM:
            ax.fill_between(a_plot, lo_plot, hi_plot,
                            color=style['color'], alpha=0.13, zorder=2, linewidth=0)

        ax.plot(a_plot, v_plot,
                color=style['color'], lw=style['lw'], ls=style['ls'], zorder=4)
        ax.fill(a_plot, v_plot,
                color=style['color'], alpha=0.08, zorder=3)
        ax.scatter(angles, vals,
                   s=22, color=style['color'], zorder=5)

    # --- etykiety osi ---
    ax.set_xticks(angles)
    ax.set_xticklabels(ordered_aas, fontsize=13)
    for lbl, aa in zip(ax.get_xticklabels(), ordered_aas):
        lbl.set_color(aa_color[aa])
        lbl.set_fontweight('bold')

    # --- etykiety promieniowe (z powrotem na skalę log₁₀) ---
    r_ticks = np.array(ax.get_yticks())
    r_ticks = r_ticks[r_ticks > 0]
    ax.set_yticks(r_ticks)
    ax.set_yticklabels([f'{v - offset:.1f}' for v in r_ticks],
                       fontsize=11, color='#555')
    ax.set_rlabel_position(180 / N)

    # --- tytuł ---
    supp_str = SUPP_FILTER if SUPP_FILTER else 'all supplements'
    ax.set_title(
        f'Amino acid profile — {matrix_label}\n'
        f'log\u2081\u2080 concentration \u00b7 {supp_str}',
        fontsize=17, fontweight='bold', pad=26)

    # --- legendy (na dole) ---
    week_handles = [
        Line2D([0], [0],
               color=WEEK_STYLES[w]['color'],
               lw=WEEK_STYLES[w]['lw'],
               ls=WEEK_STYLES[w]['ls'],
               label=WEEK_STYLES[w]['label'])
        for w in [0, 4, 8] if w in week_data
    ]
    group_handles = [
        Patch(facecolor=gdata['color'], alpha=0.75,
              label=gname.replace('\n', ' '))
        for gname, gdata in GROUPS.items()
    ]

    fig.subplots_adjust(bottom=0.14)

    leg1 = fig.legend(
        handles=week_handles,
        loc='lower center',
        bbox_to_anchor=(0.25, 0.00),
        title='Time point', framealpha=0.92,
        fontsize=13, title_fontsize=13,
        ncol=1,
    )
    leg2 = fig.legend(
        handles=group_handles,
        loc='lower center',
        bbox_to_anchor=(0.72, 0.00),
        title='Functional group', framealpha=0.92,
        fontsize=13, title_fontsize=13,
        ncol=2,
    )

    plt.savefig(out_path, dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f'Zapisano → {out_path}')


# ─────────────────────────────────────────────────────────────────────────────
# WCZYTAJ I RYSUJ
# ─────────────────────────────────────────────────────────────────────────────
osocze = pd.read_csv(os.path.join(TSV, 'osocze__A_wide__log10.tsv'), sep='\t')
mocz   = pd.read_csv(os.path.join(TSV, 'mocz__A_wide__log10.tsv'),   sep='\t')
osocze.columns = osocze.columns.str.strip()
mocz.columns   = mocz.columns.str.strip()

if SUPP_FILTER:
    osocze = osocze[osocze['suplement'] == SUPP_FILTER]
    mocz   = mocz[mocz['suplement']     == SUPP_FILTER]

draw_spider(osocze, 'Plasma',
            '#1565C0',
            os.path.join(BASE, 'spider_osocze.png'))

draw_spider(mocz,   'Urine',
            '#C62828',
            os.path.join(BASE, 'spider_mocz.png'))
