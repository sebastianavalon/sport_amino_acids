#!/usr/bin/env python3
# Purpose: Generate AUC-based spider plots.
# Usage: see README.md.

"""
Wykresy pajęczynowe oparte na AUC(0–8) z metody trapezów:
  AUC = ((C0+C4)/2)*4 + ((C4+C8)/2)*4

Generuje do figures_supp_auc/:
  A) 8 wykresów per suplement × matryce  (spider_{SUPP}_{osocze|mocz}_auc.png)
     — jedna linia = mean ± SEM AUC dla danego suplementu
  B) 2 wykresy porównawcze  (spider_all_osocze_auc.png, spider_all_mocz_auc.png)
     — 4 linie = 4 suplementy na jednym radarze
"""

import os, numpy as np, pandas as pd
from scipy.stats import kruskal
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

SHOW_SEM    = True
SUPPLEMENTS = ['WPC', 'RPI', 'PPI', 'MIX']
SUPP_COLORS = {
    'WPC': '#1565C0',
    'RPI': '#2E7D32',
    'PPI': '#6A1B9A',
    'MIX': '#BF360C',
}

BASE = os.path.dirname(os.path.abspath(__file__))
TSV  = os.path.join(BASE, 'output_tsv')
os.makedirs(os.path.join(BASE, 'figures_supp_auc'), exist_ok=True)
OUT  = os.path.join(BASE, 'figures_supp_auc')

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

# ── Kruskal-Wallis + korekcja BH (FDR) ──────────────────────────────────────
def kruskal_bh(auc_df):
    """Zwraca słownik {aa: q_value} po korekcji Benjaminiego-Hochberga."""
    pvals = {}
    for aa in ordered_aas:
        groups = [auc_df[auc_df['suplement'] == s][aa].dropna().values
                  for s in SUPPLEMENTS]
        groups = [g for g in groups if len(g) > 0]
        if len(groups) < 2:
            pvals[aa] = np.nan
            continue
        try:
            _, p = kruskal(*groups)
            pvals[aa] = p
        except Exception:
            pvals[aa] = np.nan

    aa_list = [aa for aa in ordered_aas if not np.isnan(pvals[aa])]
    p_list  = [pvals[aa] for aa in aa_list]
    if p_list:
        _, q_list, _, _ = multipletests(p_list, method='fdr_bh')
        qvals = dict(zip(aa_list, q_list))
    else:
        qvals = {}
    return {aa: qvals.get(aa, np.nan) for aa in ordered_aas}

def sig_marker(q):
    """Zwraca (symbol, kolor_tekstu) dla q/p-value Kruskal-Wallis."""
    if q is None or np.isnan(q): return None, None
    if q < 0.05:  return '*',   '#B71C1C'
    if q < 0.10:  return '\u00b7', '#616161'
    return None, None

def kruskal_raw(auc_df):
    """Zwraca słownik {aa: p_value} BEZ korekcji wielokrotnych porównań."""
    pvals = {}
    for aa in ordered_aas:
        groups = [auc_df[auc_df['suplement'] == s][aa].dropna().values
                  for s in SUPPLEMENTS]
        groups = [g for g in groups if len(g) > 0]
        if len(groups) < 2:
            pvals[aa] = np.nan
            continue
        try:
            _, p = kruskal(*groups)
            pvals[aa] = p
        except Exception:
            pvals[aa] = np.nan
    return pvals

# ── Oblicz AUC(0–8) per uczestnik ────────────────────────────────────────────
def compute_auc(df):
    """Zwraca DataFrame z AUC(0–8) per uczestnik × suplement."""
    rows = []
    for (uczestnik, supp), grp in df.groupby(['uczestnik', 'suplement']):
        c0 = grp[grp['czas'] == 0.0][ordered_aas]
        c4 = grp[grp['czas'] == 4.0][ordered_aas]
        c8 = grp[grp['czas'] == 8.0][ordered_aas]
        if c0.empty or c4.empty or c8.empty:
            continue
        c0v = c0.values[0]
        c4v = c4.values[0]
        c8v = c8.values[0]
        auc = ((c0v + c4v) / 2) * 4 + ((c4v + c8v) / 2) * 4
        rows.append({'uczestnik': uczestnik, 'suplement': supp,
                     **dict(zip(ordered_aas, auc))})
    return pd.DataFrame(rows)

# ── Wspólna funkcja tła ───────────────────────────────────────────────────────
def draw_sectors(ax, r_bg):
    start = 0
    for gdata in GROUPS.values():
        n_aa  = len(gdata['aas'])
        theta = np.linspace(angles[start] - half,
                            angles[start + n_aa - 1] + half,
                            max(4, n_aa * 12))
        ax.fill_between(theta, 0, r_bg,
                        color=gdata['color'], alpha=0.09, zorder=0, linewidth=0)
        start += n_aa

def setup_axes(ax, offset, r_max):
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

# ═══════════════════════════════════════════════════════════════════════════════
# A) Per suplement × matryce: jedna linia na wykresie
# ═══════════════════════════════════════════════════════════════════════════════
def draw_single(auc_df, supp, matrix_label, out_path):
    sub = auc_df[auc_df['suplement'] == supp][ordered_aas]
    if len(sub) < 2:
        print(f'  SKIP (za mało danych): {supp} / {matrix_label}')
        return
    mean_ = sub.mean().values
    sem_  = sub.sem().values
    n     = len(sub)

    offset = max(0.0, -mean_.min()) + 0.5   # AUC może mieć większy offset
    vals   = mean_ + offset
    hi, lo = vals + sem_, np.clip(vals - sem_, 0, None)
    r_bg   = (vals.max()) * 0.86

    fig, ax = plt.subplots(figsize=(12, 12), subplot_kw=dict(polar=True))
    ax.set_theta_offset(np.pi / 2)
    ax.set_theta_direction(-1)
    draw_sectors(ax, r_bg)

    color = SUPP_COLORS[supp]
    if SHOW_SEM:
        ax.fill_between(_close(angles), _close(lo), _close(hi),
                        color=color, alpha=0.18, zorder=2, linewidth=0)
    ax.plot(_close(angles), _close(vals), color=color, lw=2.2, zorder=4)
    ax.fill(_close(angles), _close(vals), color=color, alpha=0.15, zorder=3)
    ax.scatter(angles, vals, s=28, color=color, zorder=5)

    setup_axes(ax, offset, vals.max())
    ax.set_title(
        f'Amino acid AUC(0\u20138) \u2014 {matrix_label} \u2014 {supp}\n'
        f'Trapezoidal AUC of log\u2081\u2080 concentration (n={n})',
        fontsize=17, fontweight='bold', pad=26)

    group_handles = [
        Patch(facecolor=g['color'], alpha=0.75, label=name.replace('\n', ' '))
        for name, g in GROUPS.items()
    ]
    fig.subplots_adjust(bottom=0.12)
    fig.legend(handles=[Patch(facecolor=color, alpha=0.7, label=f'{supp} (n={n})')],
               loc='lower center', bbox_to_anchor=(0.25, 0.00),
               title='Supplement', framealpha=0.92, fontsize=13, title_fontsize=13)
    fig.legend(handles=group_handles, loc='lower center',
               bbox_to_anchor=(0.72, 0.00), title='Functional group',
               framealpha=0.92, fontsize=13, title_fontsize=13, ncol=2)

    plt.savefig(out_path, dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f'  Saved → {out_path}')

# ═══════════════════════════════════════════════════════════════════════════════
# B) Porównawczy: 4 suplementy na jednym radarze + znaczniki KW+BH
# ═══════════════════════════════════════════════════════════════════════════════
def draw_all_supps(auc_df, matrix_label, out_path):
    qvals = kruskal_bh(auc_df)

    supp_vals = {}
    for supp in SUPPLEMENTS:
        sub = auc_df[auc_df['suplement'] == supp][ordered_aas]
        if len(sub) < 2:
            continue
        supp_vals[supp] = {'mean': sub.mean().values, 'sem': sub.sem().values,
                           'n': len(sub)}

    if not supp_vals:
        return

    all_means = np.concatenate([v['mean'] for v in supp_vals.values()])
    offset    = max(0.0, -all_means.min()) + 0.5
    r_bg      = (all_means.max() + offset) * 0.86

    fig, ax = plt.subplots(figsize=(13, 13), subplot_kw=dict(polar=True))
    ax.set_theta_offset(np.pi / 2)
    ax.set_theta_direction(-1)
    draw_sectors(ax, r_bg)

    for supp, data in supp_vals.items():
        vals   = data['mean'] + offset
        sem    = data['sem']
        hi, lo = vals + sem, np.clip(vals - sem, 0, None)
        color  = SUPP_COLORS[supp]
        if SHOW_SEM:
            ax.fill_between(_close(angles), _close(lo), _close(hi),
                            color=color, alpha=0.12, zorder=2, linewidth=0)
        ax.plot(_close(angles), _close(vals), color=color, lw=2.0, zorder=4,
                label=f'{supp} (n={data["n"]})')
        ax.scatter(angles, vals, s=20, color=color, zorder=5)

    setup_axes(ax, offset, all_means.max() + offset)

    # ── znaczniki Kruskal-Wallis + BH przy szprychach ──
    r_marker = (all_means.max() + offset) * 1.10
    for i, aa in enumerate(ordered_aas):
        sym, col = sig_marker(qvals.get(aa, np.nan))
        if sym:
            ax.text(angles[i], r_marker, sym,
                    ha='center', va='center',
                    fontsize=15, fontweight='bold', color=col,
                    bbox=dict(boxstyle='round,pad=0.10', facecolor='#FFFDE7',
                              edgecolor=col, lw=0.8, alpha=0.90), zorder=8)

    ax.set_title(
        f'Amino acid AUC(0\u20138) \u2014 {matrix_label}\n'
        f'Trapezoidal AUC of log\u2081\u2080 \u00b7 all supplements compared\n'
        f'markers: Kruskal\u2013Wallis, BH\u2013FDR corrected',
        fontsize=16, fontweight='bold', pad=28)

    supp_handles = [
        Line2D([0],[0], color=SUPP_COLORS[s], lw=2.0,
               label=f'{s} (n={supp_vals[s]["n"]})')
        for s in SUPPLEMENTS if s in supp_vals
    ]
    sig_handles = [
        Patch(facecolor='#B71C1C', label='*   q\u2009<\u20090.05 (Kruskal\u2013Wallis, BH)'),
        Patch(facecolor='#9E9E9E', label='\u00b7   q\u2009<\u20090.10 (trend)'),
    ]
    group_handles = [
        Patch(facecolor=g['color'], alpha=0.75, label=name.replace('\n', ' '))
        for name, g in GROUPS.items()
    ]

    fig.subplots_adjust(bottom=0.16)
    fig.legend(handles=supp_handles, loc='lower center',
               bbox_to_anchor=(0.18, 0.00), title='Supplement',
               framealpha=0.92, fontsize=13, title_fontsize=13)
    fig.legend(handles=sig_handles, loc='lower center',
               bbox_to_anchor=(0.50, 0.00),
               title='Between-group difference',
               framealpha=0.92, fontsize=13, title_fontsize=13)
    fig.legend(handles=group_handles, loc='lower center',
               bbox_to_anchor=(0.82, 0.00), title='Functional group',
               framealpha=0.92, fontsize=13, title_fontsize=13)

    plt.savefig(out_path, dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f'  Saved → {out_path}')

    # ── wydruk wyników statystycznych ──
    sig = [(aa, qvals[aa]) for aa in ordered_aas
           if not np.isnan(qvals.get(aa, np.nan)) and qvals[aa] < 0.10]
    if sig:
        print(f'  Istotne/tendencja [{matrix_label}]:')
        for aa, q in sorted(sig, key=lambda x: x[1]):
            print(f'    {aa:<22} q = {q:.4f}{"  *" if q<0.05 else "  ·"}')
    else:
        print(f'  [{matrix_label}] brak istotnych różnic po korekcji BH (min q = '
              f'{min(v for v in qvals.values() if not np.isnan(v)):.4f})')


def draw_all_supps_raw(auc_df, matrix_label, out_path):
    """Jak draw_all_supps, ale ze surowymi p-wartościami (bez korekcji BH)."""
    pvals = kruskal_raw(auc_df)

    supp_vals = {}
    for supp in SUPPLEMENTS:
        sub = auc_df[auc_df['suplement'] == supp][ordered_aas]
        if len(sub) < 2:
            continue
        supp_vals[supp] = {'mean': sub.mean().values, 'sem': sub.sem().values,
                           'n': len(sub)}

    if not supp_vals:
        return

    all_means = np.concatenate([v['mean'] for v in supp_vals.values()])
    offset    = max(0.0, -all_means.min()) + 0.5
    r_bg      = (all_means.max() + offset) * 0.86

    fig, ax = plt.subplots(figsize=(13, 13), subplot_kw=dict(polar=True))
    ax.set_theta_offset(np.pi / 2)
    ax.set_theta_direction(-1)
    draw_sectors(ax, r_bg)

    for supp, data in supp_vals.items():
        vals   = data['mean'] + offset
        sem    = data['sem']
        hi, lo = vals + sem, np.clip(vals - sem, 0, None)
        color  = SUPP_COLORS[supp]
        if SHOW_SEM:
            ax.fill_between(_close(angles), _close(lo), _close(hi),
                            color=color, alpha=0.12, zorder=2, linewidth=0)
        ax.plot(_close(angles), _close(vals), color=color, lw=2.0, zorder=4)
        ax.scatter(angles, vals, s=20, color=color, zorder=5)

    setup_axes(ax, offset, all_means.max() + offset)

    r_marker = (all_means.max() + offset) * 1.10
    for i, aa in enumerate(ordered_aas):
        sym, col = sig_marker(pvals.get(aa, np.nan))
        if sym:
            ax.text(angles[i], r_marker, sym,
                    ha='center', va='center',
                    fontsize=15, fontweight='bold', color=col,
                    bbox=dict(boxstyle='round,pad=0.10', facecolor='#FFFDE7',
                              edgecolor=col, lw=0.8, alpha=0.90), zorder=8)

    ax.set_title(
        f'Amino acid AUC(0\u20138) \u2014 {matrix_label}\n'
        f'Trapezoidal AUC of log\u2081\u2080 \u00b7 all supplements compared\n'
        f'markers: Kruskal\u2013Wallis, uncorrected p-value',
        fontsize=16, fontweight='bold', pad=28)

    supp_handles = [
        Line2D([0],[0], color=SUPP_COLORS[s], lw=2.0,
               label=f'{s} (n={supp_vals[s]["n"]})')
        for s in SUPPLEMENTS if s in supp_vals
    ]
    sig_handles = [
        Patch(facecolor='#B71C1C', label='*   p\u2009<\u20090.05 (Kruskal\u2013Wallis, uncorrected)'),
        Patch(facecolor='#9E9E9E', label='\u00b7   p\u2009<\u20090.10 (trend)'),
    ]
    group_handles = [
        Patch(facecolor=g['color'], alpha=0.75, label=name.replace('\n', ' '))
        for name, g in GROUPS.items()
    ]

    fig.subplots_adjust(bottom=0.16)
    fig.legend(handles=supp_handles, loc='lower center',
               bbox_to_anchor=(0.18, 0.00), title='Supplement',
               framealpha=0.92, fontsize=13, title_fontsize=13)
    fig.legend(handles=sig_handles, loc='lower center',
               bbox_to_anchor=(0.50, 0.00),
               title='Between-group difference',
               framealpha=0.92, fontsize=13, title_fontsize=13)
    fig.legend(handles=group_handles, loc='lower center',
               bbox_to_anchor=(0.82, 0.00), title='Functional group',
               framealpha=0.92, fontsize=13, title_fontsize=13)

    plt.savefig(out_path, dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f'  Saved \u2192 {out_path}')

    sig = [(aa, pvals[aa]) for aa in ordered_aas
           if not np.isnan(pvals.get(aa, np.nan)) and pvals[aa] < 0.10]
    if sig:
        print(f'  Istotne/tendencja [{matrix_label}] (bez korekcji):')
        for aa, p in sorted(sig, key=lambda x: x[1]):
            print(f'    {aa:<22} p = {p:.4f}{"  *" if p<0.05 else "  ·"}')
    else:
        print(f'  [{matrix_label}] brak istotnych różnic (min p = '
              f'{min(v for v in pvals.values() if not np.isnan(v)):.4f})')

# ── Wczytaj, oblicz AUC i rysuj ─────────────────────────────────────────────
osocze = pd.read_csv(os.path.join(TSV,'osocze__A_wide__log10.tsv'), sep='\t')
mocz   = pd.read_csv(os.path.join(TSV,'mocz__A_wide__log10.tsv'),   sep='\t')
osocze.columns = osocze.columns.str.strip()
mocz.columns   = mocz.columns.str.strip()

print('Obliczam AUC...')
auc_o = compute_auc(osocze)
auc_m = compute_auc(mocz)
print(f'  AUC osocze: {len(auc_o)} uczestników × suplementów')
print(f'  AUC mocz:   {len(auc_m)} uczestników × suplementów')

# A) Per suplement
print('\n--- Per suplement × matryce ---')
for supp in SUPPLEMENTS:
    draw_single(auc_o, supp, 'Plasma',
                os.path.join(OUT, f'spider_{supp}_osocze_auc.png'))
    draw_single(auc_m, supp, 'Urine',
                os.path.join(OUT, f'spider_{supp}_mocz_auc.png'))

# B) Porównawcze z korekcją BH
print('\n--- Porównawcze z korekcją BH ---')
draw_all_supps(auc_o, 'Plasma',
               os.path.join(OUT, 'spider_all_osocze_auc.png'))
draw_all_supps(auc_m, 'Urine',
               os.path.join(OUT, 'spider_all_mocz_auc.png'))

# C) Porównawcze BEZ korekcji
print('\n--- Porównawcze bez korekcji ---')
draw_all_supps_raw(auc_o, 'Plasma',
                   os.path.join(OUT, 'spider_all_osocze_auc_raw.png'))
draw_all_supps_raw(auc_m, 'Urine',
                   os.path.join(OUT, 'spider_all_mocz_auc_raw.png'))

print('\nGotowe.')
