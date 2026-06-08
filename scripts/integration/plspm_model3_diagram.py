#!/usr/bin/env python3
# Purpose: Draw PLS-PM model 3 diagram.
# Usage: see README.md.

"""
PLS-PM Model 3 Path Diagram — Simplified: Diet → AA Retention → {Blood, Body}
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
# MODEL 3 DATA
# ============================================================

positions = {
    'diet':               (0.15, 0.50),
    'aa_retention':       (0.50, 0.50),
    'blood_biochemistry': (0.85, 0.72),
    'body_composition':   (0.85, 0.28),
}

display_names = {
    'diet':               'Diet\n(Supplement)',
    'aa_retention':       'AA Retention\nlog₁₀(Plasma/Urine)',
    'blood_biochemistry': 'Blood\nBiochemistry',
    'body_composition':   'Body\nComposition',
}

r_squared = {
    'aa_retention':       0.0998,
    'blood_biochemistry': 0.1057,
    'body_composition':   0.1798,
}

paths = [
    ('diet', 'aa_retention',               +0.316),
    ('aa_retention', 'blood_biochemistry',  -0.325),
    ('aa_retention', 'body_composition',    -0.031),
    ('blood_biochemistry', 'body_composition', +0.413),
]

outer_loadings = {
    'diet': [('WPC', 0.000), ('PPI', -0.925), ('RPI', +0.632), ('MIX', +0.341)],
    'aa_retention': [('Leucine', +0.926), ('Glutamine', +0.912), ('Valine', +0.880),
                     ('Tryptophan', +0.843), ('Glycine', +0.792), ('Arginine', +0.604),
                     ('Taurine', +0.017)],
    'blood_biochemistry': [('Cholesterol', +0.739), ('LDL', +0.742),
                           ('Triglycerides', +0.504), ('Creatinine', -0.615),
                           ('CRP', -0.250), ('HDL', +0.052)],
    'body_composition': [('Fat mass %', +0.891), ('Visceral fat', +0.783),
                         ('Waist circ.', +0.748), ('ECW/TBW', +0.706),
                         ('Phase angle', -0.382), ('SMM', +0.301)],
}

LV_COLORS = {
    'diet':               '#5E35B1',
    'aa_retention':       '#26A69A',
    'blood_biochemistry': '#66BB6A',
    'body_composition':   '#42A5F5',
}

# ============================================================
# DRAW
# ============================================================

fig, ax = plt.subplots(figsize=(24, 12))
ax.set_xlim(-0.12, 1.18)
ax.set_ylim(-0.08, 1.02)
ax.set_aspect('equal')
ax.axis('off')

BOX_W, BOX_H = 0.13, 0.09
IND_W, IND_H = 0.072, 0.023

# --- Indicator placement config per LV ---
ind_placement = {
    'diet':               ('left',  0.17),
    'aa_retention':       ('below', 0.0),
    'blood_biochemistry': ('above', 0.0),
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
            total_h = (n - 1) * 0.060
            ix = cx - offset
            iy = cy + total_h / 2 - i * 0.060
            arrow_from = (ix + IND_W, iy)
            arrow_to = (cx - BOX_W / 2, cy)
        elif side == 'right':
            total_h = (n - 1) * 0.060
            ix = cx + offset
            iy = cy + total_h / 2 - i * 0.060
            arrow_from = (ix - IND_W, iy)
            arrow_to = (cx + BOX_W / 2, cy)
        elif side == 'above':
            col = i % 3
            row = i // 3
            col_sp = 0.11
            ix = cx - col_sp + col * col_sp
            iy = cy + BOX_H / 2 + 0.07 + row * 0.055
            arrow_from = (ix, iy - IND_H)
            arrow_to = (cx, cy + BOX_H / 2)
        else:  # below
            col = i % 3
            row = i // 3
            col_sp = 0.11
            ix = cx - col_sp + col * col_sp
            iy = cy - BOX_H / 2 - 0.07 - row * 0.055
            arrow_from = (ix, iy + IND_H)
            arrow_to = (cx, cy - BOX_H / 2)

        rect = FancyBboxPatch((ix - IND_W, iy - IND_H), IND_W * 2, IND_H * 2,
                               boxstyle="round,pad=0.004",
                               facecolor='#FAFAFA', edgecolor=color,
                               linewidth=0.8, alpha=0.9)
        ax.add_patch(rect)
        ax.text(ix, iy + 0.006, name, ha='center', va='center',
                fontsize=7.5, fontweight='bold', color='#333333')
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
    rad = 0.0

    arrow = FancyArrowPatch(
        (ex1, ey1), (ex2, ey2),
        arrowstyle=style, color=color, alpha=alpha,
        connectionstyle=f"arc3,rad={rad}", zorder=2)
    ax.add_patch(arrow)

    # Label
    mx = (ex1 + ex2) / 2
    my = (ey1 + ey2) / 2
    dx, dy = ex2 - ex1, ey2 - ey1
    length = max(np.sqrt(dx**2 + dy**2), 1e-6)

    off = 0.05
    nx, ny = -dy / length * off, dx / length * off

    sig = '***' if abs(coef) > 0.3 else ('**' if abs(coef) > 0.2 else ('*' if abs(coef) > 0.1 else 'n.s.'))
    label = f'β = {coef:+.3f}{sig}'

    ax.text(mx + nx, my + ny, label,
            ha='center', va='center', fontsize=10, fontweight='bold',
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
            fontsize=10, fontweight='bold', color='white', zorder=6,
            linespacing=1.1)

    if lv in r_squared:
        r2 = r_squared[lv]
        side = ind_placement[lv][0]
        if side in ('above', 'left'):
            ry = cy - BOX_H / 2 - 0.025
            va = 'top'
        else:
            ry = cy + BOX_H / 2 + 0.025
            va = 'bottom'
        if lv == 'aa_retention':
            ax.text(cx + BOX_W / 2 + 0.02, cy, f'R²={r2:.3f}',
                    ha='left', va='center', fontsize=9.5, fontweight='bold',
                    color=color, zorder=6,
                    bbox=dict(boxstyle='round,pad=0.2', facecolor='white',
                              edgecolor=color, alpha=0.8))
        else:
            ax.text(cx, ry, f'R² = {r2:.3f}',
                    ha='center', va=va, fontsize=9.5, fontweight='bold',
                    color=color, zorder=6,
                    bbox=dict(boxstyle='round,pad=0.2', facecolor='white',
                              edgecolor=color, alpha=0.8))


# --- Title ---
ax.text(0.5, 1.03,
        'PLS-PM Model 3: Diet → AA Retention → Body Composition & Blood Biochemistry',
        ha='center', va='bottom', fontsize=16, fontweight='bold',
        transform=ax.transAxes)

ax.text(0.5, 1.00,
        'N = 116  |  Mode A (formative)  |  GoF = 0.242  |  '
        'Simplified: Plasma & Urine AA removed, Diet acts directly through Retention',
        ha='center', va='bottom', fontsize=9, color='grey',
        transform=ax.transAxes)

# --- Comparison box ---
ax.text(0.02, -0.02,
        'Model comparison:\n'
        '  Model 1 (original):    Body R²=0.009 | Blood R²=0.208 | GoF=0.361\n'
        '  Model 2 (retention):   Body R²=0.189 | Blood R²=0.024 | GoF=0.382\n'
        '  Model 3 (this):        Body R²=0.180 | Blood R²=0.106 | GoF=0.242',
        ha='left', va='top', fontsize=8.5, color='#333333',
        transform=ax.transAxes, family='monospace',
        bbox=dict(boxstyle='round,pad=0.5', facecolor='#F5F5F5',
                  edgecolor='#BBBBBB', alpha=0.9))

# --- Legend ---
legend_elements = [
    mpatches.Patch(facecolor='#1565C0', alpha=0.7, label='Positive path (β > 0)'),
    mpatches.Patch(facecolor='#C62828', alpha=0.7, label='Negative path (β < 0)'),
]
ax.legend(handles=legend_elements, loc='lower right', fontsize=9,
          frameon=True, fancybox=True, shadow=True,
          bbox_to_anchor=(1.0, -0.02), borderaxespad=0)

# Footnote
ax.text(0.50, -0.06,
        '* |β| > 0.10    ** |β| > 0.20    *** |β| > 0.30    n.s. = not significant    |    Arrow width ∝ |β|',
        ha='center', va='top', fontsize=8, color='grey',
        transform=ax.transAxes)

plt.savefig(os.path.join(FIG_DIR, 'fig16_plspm_model3_path_diagram.png'),
            dpi=300, bbox_inches='tight')
print(f"Saved: {os.path.join(FIG_DIR, 'fig16_plspm_model3_path_diagram.png')}")
plt.close()
