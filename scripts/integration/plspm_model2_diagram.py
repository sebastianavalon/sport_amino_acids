#!/usr/bin/env python3
# Purpose: Draw PLS-PM model 2 diagram.
# Usage: see README.md.

"""
PLS-PM Model 2 Path Diagram — with AA Retention block and reversed Blood→Body path
"""

import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import matplotlib.patheffects as pe

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'output')
FIG_DIR  = os.path.join(DATA_DIR, 'figures')

# ============================================================
# MODEL 2 DATA
# ============================================================

positions = {
    'diet':               (0.08, 0.50),
    'plasma_aa':          (0.38, 0.82),
    'urine_aa':           (0.72, 0.82),
    'aa_retention':       (0.55, 0.50),
    'blood_biochemistry': (0.88, 0.50),
    'body_composition':   (0.88, 0.15),
}

display_names = {
    'diet':               'Diet\n(Supplement)',
    'plasma_aa':          'Plasma\nAmino Acids',
    'urine_aa':           'Urine\nAmino Acids',
    'aa_retention':       'AA Retention\nlog₁₀(Plasma/Urine)',
    'blood_biochemistry': 'Blood\nBiochemistry',
    'body_composition':   'Body\nComposition',
}

r_squared = {
    'plasma_aa':          0.0821,
    'urine_aa':           0.1060,
    'aa_retention':       0.9705,
    'blood_biochemistry': 0.0241,
    'body_composition':   0.1886,
}

paths = [
    ('diet', 'plasma_aa',            -0.287),
    ('diet', 'urine_aa',             +0.259),
    ('plasma_aa', 'urine_aa',        +0.285),
    ('plasma_aa', 'aa_retention',    +0.359),
    ('urine_aa', 'aa_retention',     -0.996),
    ('aa_retention', 'blood_biochemistry', +0.155),
    ('aa_retention', 'body_composition',   -0.196),
    ('blood_biochemistry', 'body_composition', +0.419),
]

outer_loadings = {
    'diet': [('WPC', 0.000), ('PPI', +0.884), ('RPI', -0.759), ('MIX', -0.011)],
    'plasma_aa': [('Total AA', +0.948), ('EAA', +0.912), ('BCAA', +0.850),
                  ('Leucine', +0.856), ('NEAA', +0.813), ('Glutamine', +0.561)],
    'urine_aa': [('EAA', +0.950), ('BCAA', +0.937), ('Leucine', +0.935),
                 ('Glutamine', +0.902), ('NEAA', +0.889), ('Total AA', +0.672)],
    'aa_retention': [('BCAA', +0.953), ('Leucine', +0.933), ('Valine', +0.907),
                     ('Glutamine', +0.906), ('Glycine', +0.825), ('Tryptophan', +0.806),
                     ('Arginine', +0.572), ('Taurine', +0.124)],
    'blood_biochemistry': [('Cholesterol', +0.958), ('LDL', +0.902),
                           ('Triglycerides', +0.358), ('HDL', +0.335),
                           ('CRP', -0.239), ('Creatinine', +0.198)],
    'body_composition': [('Waist circ.', +0.872), ('Fat mass %', +0.826),
                         ('Visceral fat', +0.783), ('SMM', +0.489),
                         ('ECW/TBW', +0.354), ('Phase angle', +0.163)],
}

LV_COLORS = {
    'diet':               '#5E35B1',
    'plasma_aa':          '#EF5350',
    'urine_aa':           '#FFA726',
    'aa_retention':       '#26A69A',
    'blood_biochemistry': '#66BB6A',
    'body_composition':   '#42A5F5',
}

# ============================================================
# DRAW
# ============================================================

fig, ax = plt.subplots(figsize=(28, 13))
ax.set_xlim(-0.18, 1.22)
ax.set_ylim(-0.08, 1.02)
ax.set_aspect('equal')
ax.axis('off')

BOX_W, BOX_H = 0.13, 0.09
IND_W, IND_H = 0.072, 0.023

# --- Indicator placement config per LV ---
ind_placement = {
    'diet':               ('left',  0.17),
    'plasma_aa':          ('above', 0.0),
    'urine_aa':           ('above', 0.0),
    'aa_retention':       ('below', 0.0),
    'blood_biochemistry': ('right', 0.19),
    'body_composition':   ('below', 0.0),
}


def draw_indicators(lv):
    cx, cy = positions[lv]
    indicators = outer_loadings[lv]
    color = LV_COLORS[lv]
    side, offset = ind_placement[lv]
    n = len(indicators)

    for i, (name, loading) in enumerate(indicators):
        if side == 'left':
            total_h = (n - 1) * 0.065
            ix = cx - offset
            iy = cy + total_h / 2 - i * 0.065
            arrow_from = (ix + IND_W, iy)
            arrow_to = (cx - BOX_W / 2, cy)
        elif side == 'right':
            total_h = (n - 1) * 0.065
            ix = cx + offset
            iy = cy + total_h / 2 - i * 0.065
            arrow_from = (ix - IND_W, iy)
            arrow_to = (cx + BOX_W / 2, cy)
        elif side == 'above':
            col = i % 3
            row = i // 3
            col_sp = 0.11
            ix = cx - col_sp + col * col_sp
            iy = cy + BOX_H / 2 + 0.06 + row * 0.055
            arrow_from = (ix, iy - IND_H)
            arrow_to = (cx, cy + BOX_H / 2)
        else:  # below
            col = i % 3
            row = i // 3
            col_sp = 0.11
            ix = cx - col_sp + col * col_sp
            iy = cy - BOX_H / 2 - 0.075 - row * 0.055
            arrow_from = (ix, iy + IND_H)
            arrow_to = (cx, cy - BOX_H / 2)

        rect = FancyBboxPatch((ix - IND_W, iy - IND_H), IND_W * 2, IND_H * 2,
                               boxstyle="round,pad=0.004",
                               facecolor='#FAFAFA', edgecolor=color,
                               linewidth=0.8, alpha=0.9)
        ax.add_patch(rect)
        ax.text(ix, iy + 0.006, name, ha='center', va='center',
                fontsize=7, fontweight='bold', color='#333333')
        # WPC baseline: special label
        if name == 'WPC' and loading == 0.0:
            ax.text(ix, iy - 0.010, '(baseline)', ha='center', va='center',
                    fontsize=5.8, color='#999999', fontstyle='italic')
        else:
            ax.text(ix, iy - 0.010, f'({loading:+.3f})', ha='center', va='center',
                    fontsize=5.8, color='#666666')

        ax.annotate('', xy=arrow_to, xytext=arrow_from,
                    arrowprops=dict(arrowstyle='->', color=color, alpha=0.4, lw=0.7))


for lv in outer_loadings:
    draw_indicators(lv)


# --- Path arrows ---
def box_edge(cx, cy, tx, ty):
    dx, dy = tx - cx, ty - cy
    if abs(dx) < 1e-9 and abs(dy) < 1e-9:
        return cx, cy
    sx = (BOX_W / 2) / abs(dx) if abs(dx) > 1e-9 else 1e9
    sy = (BOX_H / 2) / abs(dy) if abs(dy) > 1e-9 else 1e9
    s = min(sx, sy)
    return cx + dx * s, cy + dy * s


for pred, dep, coef in paths:
    x1, y1 = positions[pred]
    x2, y2 = positions[dep]
    ex1, ey1 = box_edge(x1, y1, x2, y2)
    ex2, ey2 = box_edge(x2, y2, x1, y1)

    lw = 1.0 + abs(coef) * 5
    color = '#1565C0' if coef > 0 else '#C62828'
    alpha = 0.5 + min(abs(coef) * 1.2, 0.45)

    style = f"Simple,tail_width={lw},head_width={lw * 2.5},head_length=6"
    rad = 0.04
    # Slightly more curvature for crossing paths
    if pred == 'urine_aa' and dep == 'aa_retention':
        rad = -0.08
    if pred == 'plasma_aa' and dep == 'aa_retention':
        rad = 0.08

    arrow = FancyArrowPatch(
        (ex1, ey1), (ex2, ey2),
        arrowstyle=style, color=color, alpha=alpha,
        connectionstyle=f"arc3,rad={rad}", zorder=2)
    ax.add_patch(arrow)

    # Label
    mx = (ex1 + ex2) / 2
    my = (ey1 + ey2) / 2
    # Shift label along path to avoid indicator overlap
    if pred == 'aa_retention' and dep == 'body_composition':
        t = 0.65  # closer to body_comp end
        mx = ex1 + t * (ex2 - ex1)
        my = ey1 + t * (ey2 - ey1)
    dx, dy = ex2 - ex1, ey2 - ey1
    length = max(np.sqrt(dx**2 + dy**2), 1e-6)
    off = 0.05
    # Extra offset for paths that cross indicator boxes
    if pred == 'aa_retention' and dep == 'body_composition':
        off = 0.10
    if pred == 'blood_biochemistry' and dep == 'body_composition':
        off = 0.07
    nx, ny = -dy / length * off, dx / length * off

    sig = '***' if abs(coef) > 0.3 else ('**' if abs(coef) > 0.2 else ('*' if abs(coef) > 0.1 else ''))
    label = f'β = {coef:+.3f}{sig}'

    ax.text(mx + nx, my + ny, label,
            ha='center', va='center', fontsize=9.5, fontweight='bold',
            color=color,
            bbox=dict(boxstyle='round,pad=0.3', facecolor='white',
                      edgecolor=color, alpha=0.92),
            zorder=4,
            path_effects=[pe.withStroke(linewidth=2, foreground='white')])


# --- LV boxes (on top) ---
for lv, (cx, cy) in positions.items():
    color = LV_COLORS[lv]
    rect = FancyBboxPatch((cx - BOX_W / 2, cy - BOX_H / 2), BOX_W, BOX_H,
                           boxstyle="round,pad=0.012",
                           facecolor=color, edgecolor='white',
                           linewidth=2.5, alpha=0.92, zorder=5)
    ax.add_patch(rect)

    label = display_names[lv]
    ax.text(cx, cy + 0.005, label, ha='center', va='center',
            fontsize=9.5, fontweight='bold', color='white', zorder=6,
            linespacing=1.1)

    if lv in r_squared:
        r2 = r_squared[lv]
        _, side_offset = ind_placement[lv]
        side = ind_placement[lv][0]
        # Place R² on the free side of the box
        if side in ('above', 'left'):
            ry = cy - BOX_H / 2 - 0.025
            va = 'top'
        else:
            ry = cy + BOX_H / 2 + 0.025
            va = 'bottom'
        # For aa_retention (below indicators), put R² to the side
        if lv == 'aa_retention':
            ax.text(cx + BOX_W / 2 + 0.02, cy, f'R²={r2:.3f}',
                    ha='left', va='center', fontsize=9, fontweight='bold',
                    color=color, zorder=6,
                    bbox=dict(boxstyle='round,pad=0.2', facecolor='white',
                              edgecolor=color, alpha=0.8))
        elif lv == 'blood_biochemistry':
            ax.text(cx, cy + BOX_H / 2 + 0.025, f'R² = {r2:.3f}',
                    ha='center', va='bottom', fontsize=9, fontweight='bold',
                    color=color, zorder=6,
                    bbox=dict(boxstyle='round,pad=0.2', facecolor='white',
                              edgecolor=color, alpha=0.8))
        else:
            ax.text(cx, ry, f'R² = {r2:.3f}',
                    ha='center', va=va, fontsize=9, fontweight='bold',
                    color=color, zorder=6,
                    bbox=dict(boxstyle='round,pad=0.2', facecolor='white',
                              edgecolor=color, alpha=0.8))


# --- Title ---
ax.text(0.5, 1.06,
        'PLS-PM Model 2: Diet → AA Profiles → AA Retention → Body Composition & Blood',
        ha='center', va='bottom', fontsize=16, fontweight='bold',
        transform=ax.transAxes)

ax.text(0.5, 1.03,
        'N = 116  |  Mode A (formative)  |  GoF = 0.382  |  '
        'AA Retention = log₁₀(Plasma/Urine) — higher = more retained by the body',
        ha='center', va='bottom', fontsize=9, color='grey',
        transform=ax.transAxes)

# --- Comparison box ---
ax.text(0.02, -0.02,
        'Model comparison:\n'
        '  Model 1 (original):  Body Comp R² = 0.009 | Blood R² = 0.208 | GoF = 0.361\n'
        '  Model 2 (this):       Body Comp R² = 0.189 | Blood R² = 0.024 | GoF = 0.382',
        ha='left', va='top', fontsize=8.5, color='#333333',
        transform=ax.transAxes, family='monospace',
        bbox=dict(boxstyle='round,pad=0.5', facecolor='#F5F5F5',
                  edgecolor='#BBBBBB', alpha=0.9))

# --- Legend ---
legend_elements = [
    mpatches.Patch(facecolor='#1565C0', alpha=0.7, label='Positive path (β > 0)'),
    mpatches.Patch(facecolor='#C62828', alpha=0.7, label='Negative path (β < 0)'),
    mpatches.Patch(facecolor='#26A69A', alpha=0.7, label='NEW: AA Retention block'),
]
ax.legend(handles=legend_elements, loc='lower right', fontsize=9,
          frameon=True, fancybox=True, shadow=True,
          bbox_to_anchor=(1.0, -0.02), borderaxespad=0)

# Footnote
ax.text(0.50, -0.06,
        '* |β| > 0.10    ** |β| > 0.20    *** |β| > 0.30    |    Arrow width ∝ |β|',
        ha='center', va='top', fontsize=8, color='grey',
        transform=ax.transAxes)

plt.savefig(os.path.join(FIG_DIR, 'fig15_plspm_model2_path_diagram.png'),
            dpi=300, bbox_inches='tight')
print(f"Saved: {os.path.join(FIG_DIR, 'fig15_plspm_model2_path_diagram.png')}")
plt.close()
