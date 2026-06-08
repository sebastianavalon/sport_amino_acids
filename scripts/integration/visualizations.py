#!/usr/bin/env python3
# Purpose: Generate integrated exploratory figures.
# Usage: see README.md.

"""
Amino Acid Study — Graphical Report
=====================================
Comprehensive visualization of integrated amino acid, SECA, and blood data.
Generates publication-ready figures as PNG files.
"""

import os
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import seaborn as sns

warnings.filterwarnings('ignore')

# ============================================================
# CONFIGURATION
# ============================================================

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'output')
FIG_DIR  = os.path.join(DATA_DIR, 'figures')
os.makedirs(FIG_DIR, exist_ok=True)

# Style
plt.rcParams.update({
    'figure.dpi': 150,
    'savefig.dpi': 300,
    'savefig.bbox': 'tight',
    'font.size': 10,
    'axes.titlesize': 12,
    'axes.labelsize': 10,
    'xtick.labelsize': 8,
    'ytick.labelsize': 8,
    'legend.fontsize': 9,
    'figure.facecolor': 'white',
})

PALETTE = {'WPC': '#2196F3', 'RPI': '#4CAF50', 'PPI': '#FF9800', 'MIX': '#9C27B0'}
WEEK_LABELS = {0: 'Week 0\n(Baseline)', 4: 'Week 4', 8: 'Week 8'}

# Amino acid groups
BCAA = ['Leucine', 'Isoleucine', 'Valine']
EAA  = BCAA + ['Threonine', 'Methionine', 'Phenylalanine', 'Tryptophan', 'Lysine', 'Histidine']
NEAA = ['Glycine', 'Alanine', 'Serine', 'Proline', 'Asparagine', 'Glutamine',
        'Arginine', 'Tyrosine', 'Aspartic acid', 'Glutamic acid']
ALL_26 = ['Glycine', 'Alanine', 'Serine', 'Proline', 'Valine', 'Threonine', 'Isoleucine',
          'Asparagine', 'Lysine', 'Glutamine', 'Methionine', 'Histidine', 'Phenylalanine',
          'Arginine', 'Tyrosine', 'Aspartic acid', 'Glutamic acid', 'Tryptophan',
          'Sarcosine', 'Beta-alanine', 'Ornithine', 'Citrulline', 'Homoarginine',
          'GABA', 'Leucine', 'Taurine']

SECA_COLS = ['BMI', 'body_mass', 'relative_fat_mass', 'fat_free_mass', 'SMM',
             'waist_circumference', 'FFMI', 'visceral_fat', 'ECW_TBW', 'PhaseAngle']
BLOOD_COLS = ['cholesterol', 'triglycerides', 'hdl', 'ldl', 'albumin',
              'total_protein', 'creatinine', 'uric_acid', 'AST', 'ALT', 'GGT', 'LDH', 'CRP']


def load_data():
    df = pd.read_csv(os.path.join(DATA_DIR, 'final_analytic_table.csv'))
    df['week'] = df['week'].astype(int)
    df['supplement'] = pd.Categorical(df['supplement'], categories=['WPC', 'RPI', 'PPI', 'MIX'])
    return df


# ============================================================
# FIG 1: COMPLETENESS / PRESENCE HEATMAP
# ============================================================

def fig01_presence(df):
    """Presence heatmap: participant × source × timepoint."""
    print("  Fig 01: Presence heatmap...")

    pres = pd.read_csv(os.path.join(DATA_DIR, 'presence_table.csv'))

    fig, axes = plt.subplots(1, 3, figsize=(14, 8), sharey=True)
    sources = [('aa', 'Amino Acids'), ('blood', 'Blood Biochemistry'), ('seca', 'SECA')]

    for ax, (src, title) in zip(axes, sources):
        col = f'{src}_weeks'
        parts = sorted(pres['participant'].unique())
        mat = np.zeros((len(parts), 3))
        for i, p in enumerate(parts):
            row = pres[pres['participant'] == p]
            if len(row):
                wks = str(row[col].values[0])
                for j, w in enumerate([0, 4, 8]):
                    if str(w) in wks.split(','):
                        mat[i, j] = 1

        im = ax.imshow(mat, aspect='auto', cmap='YlGn', vmin=0, vmax=1,
                        interpolation='nearest')
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels(['Week 0', 'Week 4', 'Week 8'])
        ax.set_title(title, fontweight='bold')
        if ax == axes[0]:
            ax.set_yticks(range(len(parts)))
            ax.set_yticklabels(parts, fontsize=6)
            ax.set_ylabel('Participant')

    fig.suptitle('Data Completeness by Source and Timepoint', fontsize=14, fontweight='bold', y=1.02)
    legend_elements = [Patch(facecolor='#4CAF50', label='Present'),
                       Patch(facecolor='#FFFFCC', label='Missing')]
    fig.legend(handles=legend_elements, loc='lower center', ncol=2, bbox_to_anchor=(0.5, -0.02))
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, 'fig01_presence_heatmap.png'))
    plt.close()


# ============================================================
# FIG 2: AA PROFILES — BASELINE COMPARISON BY GROUP
# ============================================================

def fig02_aa_baseline_profiles(df):
    """Radar-style bar chart of baseline AA levels by supplement group."""
    print("  Fig 02: AA baseline profiles...")

    baseline = df[(df['week'] == 0) & (df['has_aa'] == True)]

    fig, axes = plt.subplots(1, 2, figsize=(16, 8))

    for ax, matrix, title in zip(axes, ['plasma', 'urine'], ['Plasma', 'Urine']):
        cols = [f'{aa}_{matrix}' for aa in ALL_26 if f'{aa}_{matrix}' in baseline.columns]
        short_names = [c.replace(f'_{matrix}', '') for c in cols]

        means = baseline.groupby('supplement')[cols].mean()

        x = np.arange(len(cols))
        w = 0.2
        for i, grp in enumerate(['WPC', 'RPI', 'PPI', 'MIX']):
            if grp in means.index:
                ax.bar(x + i * w, means.loc[grp], w, label=grp, color=PALETTE[grp], alpha=0.85)

        ax.set_xticks(x + 1.5 * w)
        ax.set_xticklabels(short_names, rotation=65, ha='right', fontsize=7)
        ax.set_ylabel('log₁₀ concentration')
        ax.set_title(f'{title} — Baseline (Week 0)', fontweight='bold')
        ax.legend(title='Supplement')
        ax.axhline(0, color='grey', linewidth=0.5, linestyle='--')
        ax.grid(axis='y', alpha=0.3)

    fig.suptitle('Amino Acid Profiles at Baseline by Supplement Group',
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, 'fig02_aa_baseline_profiles.png'))
    plt.close()


# ============================================================
# FIG 3: TIME COURSE — KEY AA BY GROUP (SPAGHETTI + MEAN)
# ============================================================

def fig03_time_course(df):
    """Time course plots for key amino acids (BCAA sums + selected individuals)."""
    print("  Fig 03: Time course plots...")

    targets = [
        ('BCAA_sum_log10_plasma', 'BCAA Sum (Plasma)'),
        ('EAA_sum_log10_plasma', 'EAA Sum (Plasma)'),
        ('BCAA_sum_log10_urine', 'BCAA Sum (Urine)'),
        ('Leucine_plasma', 'Leucine (Plasma)'),
        ('Glutamine_plasma', 'Glutamine (Plasma)'),
        ('Taurine_urine', 'Taurine (Urine)'),
    ]

    fig, axes = plt.subplots(2, 3, figsize=(16, 10))
    axes = axes.flatten()

    for ax, (col, title) in zip(axes, targets):
        if col not in df.columns:
            ax.set_visible(False)
            continue

        sub = df.dropna(subset=[col]).copy()

        for grp in ['WPC', 'RPI', 'PPI', 'MIX']:
            g = sub[sub['supplement'] == grp]
            # Individual trajectories (thin, transparent)
            for pid in g['participant'].unique():
                p = g[g['participant'] == pid].sort_values('week')
                if len(p) > 1:
                    ax.plot(p['week'], p[col], color=PALETTE[grp], alpha=0.15, linewidth=0.7)

            # Group mean ± SE
            means = g.groupby('week')[col].agg(['mean', 'sem']).reset_index()
            ax.errorbar(means['week'] + {'WPC': -0.3, 'RPI': -0.1, 'PPI': 0.1, 'MIX': 0.3}[grp],
                        means['mean'], yerr=means['sem'],
                        color=PALETTE[grp], linewidth=2, marker='o', markersize=6,
                        capsize=4, label=grp, zorder=5)

        ax.set_xticks([0, 4, 8])
        ax.set_xticklabels(['Week 0', 'Week 4', 'Week 8'])
        ax.set_title(title, fontweight='bold')
        ax.set_ylabel('log₁₀')
        ax.grid(alpha=0.3)

    axes[0].legend(title='Supplement', loc='best', fontsize=8)
    fig.suptitle('Time Course of Amino Acid Levels by Supplement Group',
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, 'fig03_time_course.png'))
    plt.close()


# ============================================================
# FIG 4: DELTAS — CHANGE FROM BASELINE (BOXPLOTS)
# ============================================================

def fig04_deltas_boxplot(df):
    """Boxplots of delta (change from baseline) for each AA by group."""
    print("  Fig 04: Delta boxplots...")

    fig, axes = plt.subplots(2, 2, figsize=(18, 14))

    configs = [
        (axes[0, 0], 'plasma', 8, 'Plasma — Δ (Week 8 − Week 0)'),
        (axes[0, 1], 'urine',  8, 'Urine — Δ (Week 8 − Week 0)'),
        (axes[1, 0], 'plasma', 4, 'Plasma — Δ (Week 4 − Week 0)'),
        (axes[1, 1], 'urine',  4, 'Urine — Δ (Week 4 − Week 0)'),
    ]

    for ax, matrix, week, title in configs:
        sub = df[df['week'] == week].copy()
        dcols = [f'delta_{aa}_{matrix}' for aa in ALL_26 if f'delta_{aa}_{matrix}' in sub.columns]
        short = [c.replace(f'delta_', '').replace(f'_{matrix}', '') for c in dcols]

        data_long = []
        for col, name in zip(dcols, short):
            for _, row in sub[['supplement', col]].dropna().iterrows():
                data_long.append({'AA': name, 'supplement': row['supplement'], 'delta': row[col]})

        if not data_long:
            ax.set_visible(False)
            continue

        data_long = pd.DataFrame(data_long)

        sns.boxplot(data=data_long, x='AA', y='delta', hue='supplement',
                    palette=PALETTE, ax=ax, fliersize=2, linewidth=0.7,
                    showfliers=False)
        sns.stripplot(data=data_long, x='AA', y='delta', hue='supplement',
                      palette=PALETTE, ax=ax, dodge=True, size=2, alpha=0.4,
                      legend=False)

        ax.set_xticklabels(short, rotation=65, ha='right', fontsize=7)
        ax.axhline(0, color='red', linewidth=0.8, linestyle='--', alpha=0.6)
        ax.set_title(title, fontweight='bold')
        ax.set_ylabel('Δ log₁₀')
        ax.set_xlabel('')
        ax.grid(axis='y', alpha=0.3)
        ax.legend(title='Supplement', fontsize=7, title_fontsize=8)

    fig.suptitle('Change from Baseline by Amino Acid and Supplement Group',
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, 'fig04_deltas_boxplot.png'))
    plt.close()


# ============================================================
# FIG 5: CORRELATION HEATMAP — PLASMA vs URINE
# ============================================================

def fig05_plasma_urine_corr(df):
    """Correlation heatmap between plasma and urine amino acids."""
    print("  Fig 05: Plasma-urine correlation heatmap...")

    baseline = df[(df['week'] == 0) & (df['has_aa'] == True)]
    p_cols = [f'{aa}_plasma' for aa in ALL_26 if f'{aa}_plasma' in baseline.columns]
    u_cols = [f'{aa}_urine' for aa in ALL_26 if f'{aa}_urine' in baseline.columns]

    p_data = baseline[p_cols].rename(columns={c: c.replace('_plasma', '') for c in p_cols})
    u_data = baseline[u_cols].rename(columns={c: c.replace('_urine', '') for c in u_cols})

    common = sorted(set(p_data.columns) & set(u_data.columns))
    corr = p_data[common].corrwith(u_data[common]).sort_values()

    # Full cross-correlation matrix
    cross_corr = np.zeros((len(common), len(common)))
    for i, aa_p in enumerate(common):
        for j, aa_u in enumerate(common):
            valid = baseline[[f'{aa_p}_plasma', f'{aa_u}_urine']].dropna()
            if len(valid) > 2:
                cross_corr[i, j] = valid.corr().iloc[0, 1]

    fig, axes = plt.subplots(1, 2, figsize=(18, 8))

    # Diagonal correlations bar chart
    ax = axes[0]
    colors = ['#E53935' if v < 0 else '#43A047' for v in corr.values]
    ax.barh(range(len(corr)), corr.values, color=colors, alpha=0.8)
    ax.set_yticks(range(len(corr)))
    ax.set_yticklabels(corr.index, fontsize=8)
    ax.axvline(0, color='black', linewidth=0.5)
    ax.set_xlabel('Pearson r (Plasma vs Urine)')
    ax.set_title('Same-AA Correlation:\nPlasma vs Urine (Baseline)', fontweight='bold')
    ax.grid(axis='x', alpha=0.3)

    # Full cross-correlation heatmap
    ax2 = axes[1]
    im = ax2.imshow(cross_corr, cmap='RdBu_r', vmin=-1, vmax=1, aspect='auto')
    ax2.set_xticks(range(len(common)))
    ax2.set_xticklabels(common, rotation=65, ha='right', fontsize=7)
    ax2.set_yticks(range(len(common)))
    ax2.set_yticklabels(common, fontsize=7)
    ax2.set_xlabel('Urine AA')
    ax2.set_ylabel('Plasma AA')
    ax2.set_title('Cross-Correlation:\nPlasma (rows) vs Urine (cols)', fontweight='bold')
    plt.colorbar(im, ax=ax2, label='Pearson r', shrink=0.8)

    fig.suptitle('Plasma–Urine Amino Acid Correlations at Baseline',
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, 'fig05_plasma_urine_correlation.png'))
    plt.close()


# ============================================================
# FIG 6: CORRELATION HEATMAP — AA vs SECA / BLOOD
# ============================================================

def fig06_aa_seca_blood_corr(df):
    """Correlation heatmap: AA sums/key AAs vs SECA body composition & blood markers."""
    print("  Fig 06: AA vs SECA/Blood correlation...")

    baseline = df[(df['week'] == 0)].dropna(subset=['BMI'])

    # AA features to include
    aa_feats = []
    for prefix in ['BCAA_sum_log10', 'EAA_sum_log10', 'Total_AA_sum_log10']:
        for mx in ['plasma', 'urine']:
            col = f'{prefix}_{mx}'
            if col in baseline.columns:
                aa_feats.append(col)
    for aa in ['Leucine', 'Glutamine', 'Glycine', 'Alanine', 'Taurine', 'Arginine']:
        for mx in ['plasma', 'urine']:
            col = f'{aa}_{mx}'
            if col in baseline.columns:
                aa_feats.append(col)

    # Body comp + blood features
    body_feats = [c for c in SECA_COLS + BLOOD_COLS if c in baseline.columns]

    # Compute correlation matrix
    corr = baseline[aa_feats + body_feats].corr().loc[aa_feats, body_feats]

    fig, ax = plt.subplots(figsize=(16, 10))
    sns.heatmap(corr, cmap='RdBu_r', center=0, vmin=-0.7, vmax=0.7,
                annot=True, fmt='.2f', annot_kws={'size': 7},
                ax=ax, linewidths=0.5, linecolor='white',
                xticklabels=[c.replace('_', ' ') for c in body_feats],
                yticklabels=[c.replace('_', ' ') for c in aa_feats])

    ax.set_title('Correlations: Amino Acids vs Body Composition & Blood Markers (Baseline)',
                 fontsize=13, fontweight='bold')
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right', fontsize=8)
    ax.set_yticklabels(ax.get_yticklabels(), fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, 'fig06_aa_vs_seca_blood_corr.png'))
    plt.close()


# ============================================================
# FIG 7: SECA BODY COMPOSITION — TIME COURSE BY GROUP
# ============================================================

def fig07_seca_timecourse(df):
    """SECA body composition changes over time by supplement group."""
    print("  Fig 07: SECA time course...")

    targets = [
        ('body_mass', 'Body Mass (kg)'),
        ('BMI', 'BMI'),
        ('relative_fat_mass', 'Relative Fat Mass (%)'),
        ('SMM', 'Skeletal Muscle Mass (kg)'),
        ('PhaseAngle', 'Phase Angle (°)'),
        ('ECW_TBW', 'ECW/TBW'),
    ]

    fig, axes = plt.subplots(2, 3, figsize=(16, 10))
    axes = axes.flatten()

    for ax, (col, title) in zip(axes, targets):
        if col not in df.columns:
            ax.set_visible(False)
            continue

        sub = df.dropna(subset=[col])
        for grp in ['WPC', 'RPI', 'PPI', 'MIX']:
            g = sub[sub['supplement'] == grp]
            means = g.groupby('week')[col].agg(['mean', 'sem']).reset_index()
            offset = {'WPC': -0.3, 'RPI': -0.1, 'PPI': 0.1, 'MIX': 0.3}[grp]
            ax.errorbar(means['week'] + offset, means['mean'], yerr=means['sem'],
                        color=PALETTE[grp], linewidth=2, marker='o', markersize=6,
                        capsize=4, label=grp)

        ax.set_xticks([0, 4, 8])
        ax.set_xticklabels(['Week 0', 'Week 4', 'Week 8'])
        ax.set_title(title, fontweight='bold')
        ax.grid(alpha=0.3)

    axes[0].legend(title='Supplement', fontsize=8)
    fig.suptitle('Body Composition Changes Over Time by Supplement Group',
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, 'fig07_seca_timecourse.png'))
    plt.close()


# ============================================================
# FIG 8: BLOOD BIOCHEMISTRY — BOXPLOTS BY GROUP AND TIME
# ============================================================

def fig08_blood_boxplots(df):
    """Blood biochemistry markers: boxplots by group at each timepoint."""
    print("  Fig 08: Blood biochemistry boxplots...")

    targets = [
        ('cholesterol', 'Cholesterol'),
        ('hdl', 'HDL'),
        ('ldl', 'LDL'),
        ('triglycerides', 'Triglycerides'),
        ('CRP', 'CRP'),
        ('albumin', 'Albumin'),
        ('creatinine', 'Creatinine'),
        ('uric_acid', 'Uric Acid'),
        ('AST', 'AST'),
        ('ALT', 'ALT'),
        ('GGT', 'GGT'),
        ('LDH', 'LDH'),
    ]

    fig, axes = plt.subplots(3, 4, figsize=(20, 14))
    axes = axes.flatten()

    for ax, (col, title) in zip(axes, targets):
        if col not in df.columns:
            ax.set_visible(False)
            continue

        sub = df.dropna(subset=[col]).copy()
        sub['week_str'] = sub['week'].map({0: 'W0', 4: 'W4', 8: 'W8'})

        sns.boxplot(data=sub, x='week_str', y=col, hue='supplement',
                    palette=PALETTE, ax=ax, fliersize=2, linewidth=0.7)
        ax.set_title(title, fontweight='bold')
        ax.set_xlabel('')
        ax.grid(axis='y', alpha=0.3)
        ax.legend().remove()

    # Common legend
    handles = [Patch(facecolor=PALETTE[g], label=g) for g in ['WPC', 'RPI', 'PPI', 'MIX']]
    fig.legend(handles=handles, loc='lower center', ncol=4, fontsize=10,
               title='Supplement', bbox_to_anchor=(0.5, -0.01))

    fig.suptitle('Blood Biochemistry Markers by Supplement Group and Timepoint',
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, 'fig08_blood_boxplots.png'))
    plt.close()


# ============================================================
# FIG 9: URINE/PLASMA RATIO — BY GROUP AND TIME
# ============================================================

def fig09_urine_plasma_ratio(df):
    """Urine/plasma ratio (log10) for key amino acids."""
    print("  Fig 09: Urine/plasma ratio...")

    ratio_cols = [c for c in df.columns if c.startswith('ratio_log10_')]
    if not ratio_cols:
        print("    No ratio columns found, skipping.")
        return

    key_aa = ['Leucine', 'Isoleucine', 'Valine', 'Glycine', 'Alanine',
              'Glutamine', 'Taurine', 'Arginine', 'Tryptophan']
    targets = [f'ratio_log10_{aa}' for aa in key_aa if f'ratio_log10_{aa}' in df.columns]

    fig, axes = plt.subplots(3, 3, figsize=(16, 12))
    axes = axes.flatten()

    for ax, col in zip(axes, targets):
        aa_name = col.replace('ratio_log10_', '')
        sub = df.dropna(subset=[col])

        for grp in ['WPC', 'RPI', 'PPI', 'MIX']:
            g = sub[sub['supplement'] == grp]
            means = g.groupby('week')[col].agg(['mean', 'sem']).reset_index()
            offset = {'WPC': -0.3, 'RPI': -0.1, 'PPI': 0.1, 'MIX': 0.3}[grp]
            ax.errorbar(means['week'] + offset, means['mean'], yerr=means['sem'],
                        color=PALETTE[grp], linewidth=2, marker='s', markersize=5,
                        capsize=4, label=grp)

        ax.set_xticks([0, 4, 8])
        ax.set_xticklabels(['W0', 'W4', 'W8'])
        ax.set_title(aa_name, fontweight='bold')
        ax.set_ylabel('log₁₀(Urine/Plasma)')
        ax.axhline(0, color='grey', linewidth=0.5, linestyle='--')
        ax.grid(alpha=0.3)

    axes[0].legend(title='Supplement', fontsize=7)
    for i in range(len(targets), len(axes)):
        axes[i].set_visible(False)

    fig.suptitle('Urine/Plasma Amino Acid Ratio Over Time',
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, 'fig09_urine_plasma_ratio.png'))
    plt.close()


# ============================================================
# FIG 10: PCA OVERVIEW
# ============================================================

def fig10_pca(df):
    """PCA biplot of all amino acids (plasma) colored by group, shaped by timepoint."""
    print("  Fig 10: PCA biplot...")

    from sklearn.preprocessing import StandardScaler
    from sklearn.decomposition import PCA

    p_cols = [f'{aa}_plasma' for aa in ALL_26 if f'{aa}_plasma' in df.columns]
    sub = df.dropna(subset=p_cols + ['supplement']).copy()

    X = sub[p_cols].values
    scaler = StandardScaler()
    X_sc = scaler.fit_transform(X)

    pca = PCA(n_components=2)
    scores = pca.fit_transform(X_sc)
    sub['PC1'] = scores[:, 0]
    sub['PC2'] = scores[:, 1]

    fig, axes = plt.subplots(1, 2, figsize=(16, 7))

    # Scores colored by supplement
    ax = axes[0]
    markers = {0: 'o', 4: 's', 8: '^'}
    for grp in ['WPC', 'RPI', 'PPI', 'MIX']:
        for wk in [0, 4, 8]:
            g = sub[(sub['supplement'] == grp) & (sub['week'] == wk)]
            ax.scatter(g['PC1'], g['PC2'], c=PALETTE[grp], marker=markers[wk],
                       s=50, alpha=0.7, edgecolors='white', linewidths=0.5,
                       label=f'{grp} W{wk}')

    ax.set_xlabel(f'PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)')
    ax.set_ylabel(f'PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)')
    ax.set_title('PCA Scores — Plasma Amino Acids', fontweight='bold')
    ax.grid(alpha=0.3)
    ax.axhline(0, color='grey', linewidth=0.3)
    ax.axvline(0, color='grey', linewidth=0.3)

    # Simplified legend
    handles = ([Patch(facecolor=PALETTE[g], label=g) for g in ['WPC', 'RPI', 'PPI', 'MIX']] +
               [Line2D([0], [0], marker=markers[w], color='grey', linestyle='None',
                        markersize=7, label=f'Week {w}') for w in [0, 4, 8]])
    ax.legend(handles=handles, fontsize=7, ncol=2)

    # Loadings biplot
    ax2 = axes[1]
    loadings = pca.components_.T
    short_names = [c.replace('_plasma', '') for c in p_cols]
    for i, name in enumerate(short_names):
        ax2.arrow(0, 0, loadings[i, 0] * 3, loadings[i, 1] * 3,
                  head_width=0.08, head_length=0.04, fc='#333333', ec='#333333', alpha=0.6)
        ax2.text(loadings[i, 0] * 3.3, loadings[i, 1] * 3.3, name,
                 fontsize=7, ha='center', va='center')

    ax2.set_xlabel(f'PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)')
    ax2.set_ylabel(f'PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)')
    ax2.set_title('PCA Loadings — Plasma Amino Acids', fontweight='bold')
    ax2.grid(alpha=0.3)
    ax2.axhline(0, color='grey', linewidth=0.3)
    ax2.axvline(0, color='grey', linewidth=0.3)

    fig.suptitle('Principal Component Analysis of Plasma Amino Acid Profiles',
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, 'fig10_pca_plasma.png'))
    plt.close()


# ============================================================
# FIG 11: FULL CORRELATION MATRIX — ALL DOMAINS
# ============================================================

def fig11_full_corr_matrix(df):
    """Large correlation matrix across AA sums, SECA, blood (baseline)."""
    print("  Fig 11: Full cross-domain correlation matrix...")

    baseline = df[(df['week'] == 0)].copy()

    feat_cols = []
    # AA sums
    for prefix in ['BCAA_sum_log10', 'EAA_sum_log10', 'NEAA_sum_log10', 'Total_AA_sum_log10']:
        for mx in ['plasma', 'urine']:
            col = f'{prefix}_{mx}'
            if col in baseline.columns:
                feat_cols.append(col)
    # Key individual AA
    for aa in ['Leucine', 'Valine', 'Glutamine', 'Glycine', 'Taurine']:
        for mx in ['plasma', 'urine']:
            col = f'{aa}_{mx}'
            if col in baseline.columns:
                feat_cols.append(col)
    # SECA
    feat_cols += [c for c in SECA_COLS if c in baseline.columns]
    # Blood
    feat_cols += [c for c in BLOOD_COLS if c in baseline.columns]

    corr = baseline[feat_cols].corr()

    fig, ax = plt.subplots(figsize=(20, 18))
    mask = np.triu(np.ones_like(corr, dtype=bool), k=1)
    sns.heatmap(corr, mask=mask, cmap='RdBu_r', center=0, vmin=-1, vmax=1,
                annot=False, ax=ax, linewidths=0.3, linecolor='white',
                xticklabels=[c.replace('_', ' ') for c in feat_cols],
                yticklabels=[c.replace('_', ' ') for c in feat_cols])

    ax.set_title('Cross-Domain Correlation Matrix (Baseline)\nAA Sums + Key AAs + SECA + Blood',
                 fontsize=13, fontweight='bold')
    ax.set_xticklabels(ax.get_xticklabels(), rotation=55, ha='right', fontsize=7)
    ax.set_yticklabels(ax.get_yticklabels(), fontsize=7)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, 'fig11_full_correlation_matrix.png'))
    plt.close()


# ============================================================
# FIG 12: SAMPLE SIZE / N PER GROUP × TIMEPOINT
# ============================================================

def fig12_sample_sizes(df):
    """Bar chart of sample sizes per supplement × timepoint."""
    print("  Fig 12: Sample sizes...")

    fig, axes = plt.subplots(1, 3, figsize=(14, 5))
    titles_data = [
        ('Amino Acids (Plasma)', df[df['has_aa'] == True]),
        ('Blood Biochemistry', df[df['has_blood'] == True]),
        ('SECA', df[df['has_seca'] == True]),
    ]

    for ax, (title, sub) in zip(axes, titles_data):
        counts = sub.groupby(['supplement', 'week']).size().unstack(fill_value=0)
        counts.plot(kind='bar', ax=ax, color=['#81D4FA', '#4FC3F7', '#0288D1'],
                    edgecolor='white', linewidth=0.5)
        ax.set_title(title, fontweight='bold')
        ax.set_xlabel('Supplement')
        ax.set_ylabel('N')
        ax.set_xticklabels(ax.get_xticklabels(), rotation=0)
        ax.legend(title='Week', labels=['W0', 'W4', 'W8'])
        # Annotate bars
        for p in ax.patches:
            if p.get_height() > 0:
                ax.annotate(f'{int(p.get_height())}',
                            (p.get_x() + p.get_width() / 2., p.get_height()),
                            ha='center', va='bottom', fontsize=8)
        ax.grid(axis='y', alpha=0.3)

    fig.suptitle('Sample Size per Supplement Group and Timepoint',
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, 'fig12_sample_sizes.png'))
    plt.close()


# ============================================================
# MAIN
# ============================================================

def main():
    print("AMINO ACID STUDY — GRAPHICAL REPORT (Python)")
    print("=" * 50)

    df = load_data()
    print(f"Loaded: {df.shape[0]} rows × {df.shape[1]} columns\n")

    fig01_presence(df)
    fig02_aa_baseline_profiles(df)
    fig03_time_course(df)
    fig04_deltas_boxplot(df)
    fig05_plasma_urine_corr(df)
    fig06_aa_seca_blood_corr(df)
    fig07_seca_timecourse(df)
    fig08_blood_boxplots(df)
    fig09_urine_plasma_ratio(df)
    fig10_pca(df)
    fig11_full_corr_matrix(df)
    fig12_sample_sizes(df)

    print(f"\n{'=' * 50}")
    print(f"ALL FIGURES SAVED: {FIG_DIR}")
    for f in sorted(os.listdir(FIG_DIR)):
        sz = os.path.getsize(os.path.join(FIG_DIR, f))
        print(f"  {f} ({sz:,} bytes)")


if __name__ == '__main__':
    main()
