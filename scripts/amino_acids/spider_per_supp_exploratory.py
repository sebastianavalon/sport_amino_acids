#!/usr/bin/env python3
# Purpose: Generate exploratory supplement-specific spider plots.
# Usage: see README.md.

"""
8 eksploracyjnych wykresów pajęczynowych (log₁₀):
  spider_{SUPP}_{osocze|mocz}.png
  — dla każdego z 4 suplementów (WPC, RPI, PPI, MIX)
    i każdej matrycy oddzielnie,
    tygodnie 0 / 4 / 8 jako trzy osobne linie.
"""

import os, numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

SHOW_SEM    = True
SUPPLEMENTS = ['WPC', 'RPI', 'PPI', 'MIX']

BASE = os.path.dirname(os.path.abspath(__file__))
TSV  = os.path.join(BASE, 'output_tsv')
OUT  = os.path.join(BASE, 'output_tsv', '..', 'figures_supp')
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

WEEK_STYLES = {
    0: {'color': '#1565C0', 'lw': 2.0, 'ls': '-',  'label': 'Week 0 (baseline)'},
    4: {'color': '#00897B', 'lw': 2.0, 'ls': '--', 'label': 'Week 4'},
    8: {'color': '#C62828', 'lw': 2.2, 'ls': '-',  'label': 'Week 8'},
}
angles = np.linspace(0, 2 * np.pi, N, endpoint=False)
half   = (angles[1] - angles[0]) / 2
_close = lambda a: np.append(a, a[0])

# ── Funkcja rysująca jeden radar ─────────────────────────────────────────────
def draw_spider(df, supp, matrix_label, out_path):
    week_data = {}
    for w in [0, 4, 8]:
        sub = df[(df['suplement'] == supp) & (df['czas'] == float(w))][ordered_aas]
        if len(sub) < 2:
            continue
        week_data[w] = {'mean': sub.mean().values, 'sem': sub.sem().values,
                        'n': len(sub)}

    if not week_data:
        print(f'  SKIP: brak danych dla {supp} / {matrix_label}')
        return

    all_means = np.concatenate([v['mean'] for v in week_data.values()])
    offset    = max(0.0, -all_means.min()) + 0.1

    fig, ax = plt.subplots(figsize=(12, 12), subplot_kw=dict(polar=True))
    ax.set_theta_offset(np.pi / 2)
    ax.set_theta_direction(-1)

    r_bg = (all_means.max() + offset) * 0.86
    start = 0
    for gdata in GROUPS.values():
        n_aa  = len(gdata['aas'])
        theta = np.linspace(angles[start] - half,
                            angles[start + n_aa - 1] + half,
                            max(4, n_aa * 12))
        ax.fill_between(theta, 0, r_bg,
                        color=gdata['color'], alpha=0.09, zorder=0, linewidth=0)
        start += n_aa

    for w, style in WEEK_STYLES.items():
        if w not in week_data:
            continue
        vals    = week_data[w]['mean'] + offset
        sem     = week_data[w]['sem']
        hi, lo  = vals + sem, np.clip(vals - sem, 0, None)
        n       = week_data[w]['n']
        if SHOW_SEM:
            ax.fill_between(_close(angles), _close(lo), _close(hi),
                            color=style['color'], alpha=0.13, zorder=2, linewidth=0)
        ax.plot(_close(angles), _close(vals),
                color=style['color'], lw=style['lw'], ls=style['ls'], zorder=4,
                label=f"{style['label']} (n={n})")
        ax.fill(_close(angles), _close(vals),
                color=style['color'], alpha=0.08, zorder=3)
        ax.scatter(angles, vals, s=22, color=style['color'], zorder=5)

    ax.set_xticks(angles)
    ax.set_xticklabels(ordered_aas, fontsize=13)
    for lbl, aa in zip(ax.get_xticklabels(), ordered_aas):
        lbl.set_color(aa_color[aa])
        lbl.set_fontweight('bold')

    r_ticks = np.array(ax.get_yticks())
    r_ticks = r_ticks[r_ticks > 0]
    ax.set_yticks(r_ticks)
    ax.set_yticklabels([f'{v - offset:.1f}' for v in r_ticks],
                       fontsize=11, color='#555')
    ax.set_rlabel_position(180 / N)

    ax.set_title(
        f'Amino acid profile \u2014 {matrix_label} \u2014 {supp}\n'
        f'log\u2081\u2080 concentration',
        fontsize=17, fontweight='bold', pad=26)

    # legendy — na dole
    week_handles = [
        Line2D([0],[0], color=WEEK_STYLES[w]['color'], lw=WEEK_STYLES[w]['lw'],
               ls=WEEK_STYLES[w]['ls'],
               label=f"{WEEK_STYLES[w]['label']} (n={week_data[w]['n']})")
        for w in [0,4,8] if w in week_data
    ]
    group_handles = [
        Patch(facecolor=g['color'], alpha=0.75, label=name.replace('\n',' '))
        for name, g in GROUPS.items()
    ]
    fig.subplots_adjust(bottom=0.14)
    fig.legend(handles=week_handles, loc='lower center',
               bbox_to_anchor=(0.25, 0.00), title='Time point',
               framealpha=0.92, fontsize=13, title_fontsize=13)
    fig.legend(handles=group_handles, loc='lower center',
               bbox_to_anchor=(0.72, 0.00), title='Functional group',
               framealpha=0.92, fontsize=13, title_fontsize=13, ncol=2)

    plt.savefig(out_path, dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f'  Saved → {out_path}')

# ── Wczytaj i rysuj ──────────────────────────────────────────────────────────
osocze = pd.read_csv(os.path.join(TSV,'osocze__A_wide__log10.tsv'), sep='\t')
mocz   = pd.read_csv(os.path.join(TSV,'mocz__A_wide__log10.tsv'),   sep='\t')
osocze.columns = osocze.columns.str.strip()
mocz.columns   = mocz.columns.str.strip()

for supp in SUPPLEMENTS:
    print(f'\n--- {supp} ---')
    draw_spider(osocze, supp, 'Plasma',
                os.path.join(OUT, f'spider_{supp}_osocze.png'))
    draw_spider(mocz,   supp, 'Urine',
                os.path.join(OUT, f'spider_{supp}_mocz.png'))

print('\nGotowe.')
