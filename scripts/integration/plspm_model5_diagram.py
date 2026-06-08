#!/usr/bin/env python3
# Purpose: Draw the final PLS-PM model 5 diagram.
# Usage: see README.md.

"""
PLS-PM Model 5 Path Diagram — Diet → {Plasma, Urine} → AA Retention → Blood → Body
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
# MODEL 5 DATA
# ============================================================

# Vertical layout: top to bottom
positions = {
    'diet':               (0.50, 0.95),
    'plasma_aa':          (0.30, 0.78),
    'urine_aa':           (0.70, 0.78),
    'aa_retention':       (0.50, 0.61),
    'blood_biochemistry': (0.50, 0.38),
    'body_composition':   (0.50, 0.15),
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
    'plasma_aa':          0.0858,
    'urine_aa':           0.1030,
    'aa_retention':       0.9704,
    'blood_biochemistry': 0.0897,
    'body_composition':   0.1754,
}

paths = [
    ('diet', 'plasma_aa',              -0.293),
    ('diet', 'urine_aa',              +0.258),
    ('plasma_aa', 'urine_aa',         +0.281),
    ('plasma_aa', 'aa_retention',     +0.341),
    ('urine_aa', 'aa_retention',      -0.997),
    ('aa_retention', 'blood_biochemistry', -0.299),
    ('blood_biochemistry', 'body_composition', +0.419),
]

outer_loadings = {
    'diet': [('WPC', 0.000), ('PPI', +0.928), ('RPI', -0.671), ('MIX', -0.248)],
    'plasma_aa': [('Total AA', +0.955), ('EAA', +0.885), ('NEAA', +0.841),
                  ('Leucine', +0.832), ('BCAA', +0.817), ('Glutamine', +0.613)],
    'urine_aa': [('EAA', +0.939), ('BCAA', +0.923), ('Leucine', +0.915),
                 ('NEAA', +0.913), ('Glutamine', +0.909), ('Total AA', +0.711)],
    'aa_retention': [('Leucine', +0.919), ('Glutamine', +0.917), ('Valine', +0.882),
                     ('Glycine', +0.833), ('Tryptophan', +0.816), ('Arginine', +0.611),
                     ('Taurine', +0.130)],
    'blood_biochemistry': [('LDL', +0.751), ('Cholesterol', +0.746),
                           ('Triglycerides', +0.514), ('Creatinine', -0.603),
                           ('CRP', -0.243), ('HDL', +0.046)],
    'body_composition': [('Fat mass %', +0.893), ('Visceral fat', +0.782),
                         ('Waist circ.', +0.763), ('ECW/TBW', +0.703),
                         ('Phase angle', -0.366), ('SMM', +0.321)],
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

fig, ax = plt.subplots(figsize=(18, 26))
ax.set_xlim(-0.10, 1.10)
ax.set_ylim(-0.07, 1.07)
ax.set_aspect('equal')
ax.axis('off')

BOX_W, BOX_H = 0.13, 0.07
IND_W, IND_H = 0.068, 0.020

# Indicators: left or right of each LV
ind_placement = {
    'diet':               ('right', 0.18),
    'plasma_aa':          ('left',  0.18),
    'urine_aa':           ('right', 0.18),
    'aa_retention':       ('left',  0.22),
    'blood_biochemistry': ('right', 0.18),
    'body_composition':   ('left',  0.18),
}



def draw_indicators(lv):
    cx, cy = positions[lv]
    indicators = outer_loadings[lv]
    color = LV_COLORS[lv]
    side, offset = ind_placement[lv]
    n = len(indicators)

    # Lower all AA Retention indicators as a block (not symmetrically)
    y_shift = 0.0
    if lv == 'aa_retention':
        y_shift = -0.09  # Lower by one box height plus margin

    for i, (name, loading) in enumerate(indicators):
        sp = 0.048
        total_h = (n - 1) * sp
        if side == 'left':
            ix = cx - offset
            iy = cy + total_h / 2 - i * sp + y_shift
            arrow_from = (ix + IND_W, iy)
            arrow_to = (cx - BOX_W / 2, cy)
        else:  # right
            ix = cx + offset
            iy = cy + total_h / 2 - i * sp + y_shift
            arrow_from = (ix - IND_W, iy)
            arrow_to = (cx + BOX_W / 2, cy)

        rect = FancyBboxPatch((ix - IND_W, iy - IND_H), IND_W * 2, IND_H * 2,
                               boxstyle="round,pad=0.004",
                               facecolor='#FAFAFA', edgecolor=color,
                               linewidth=0.8, alpha=0.9)
        ax.add_patch(rect)
        ax.text(ix, iy + 0.006, name, ha='center', va='center',
                fontsize=7, fontweight='bold', color='#333333')
        if name == 'WPC' and loading == 0.0:
            ax.text(ix, iy - 0.010, '(baseline)', ha='center', va='center',
                    fontsize=5.5, color='#999999', fontstyle='italic')
        else:
            ax.text(ix, iy - 0.010, f'({loading:+.3f})', ha='center', va='center',
                    fontsize=5.5, color='#666666')

        ax.annotate('', xy=arrow_to, xytext=arrow_from,
                    arrowprops=dict(arrowstyle='->', color=color, alpha=0.4, lw=0.7))

# Draw all indicator blocks for all LVs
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



# Draw path arrows and labels, with special handling for Diet→Urine AA label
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
    if pred == 'plasma_aa' and dep == 'urine_aa':
        rad = 0.15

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

    off = 0.04
    nx, ny = -dy / length * off, dx / length * off

    sig = '***' if abs(coef) > 0.3 else ('**' if abs(coef) > 0.2 else ('*' if abs(coef) > 0.1 else ''))
    label = f'β = {coef:+.3f}{sig}'

    # Move Diet→Urine AA label to the right of the arrow
    if pred == 'diet' and dep == 'urine_aa':
        nx, ny = abs(nx) * 2.2, abs(ny) * 0.5  # right and slightly down
        ax.text(mx + nx, my - ny, label,
                ha='left', va='center', fontsize=8.5, fontweight='bold',
                color=color,
                bbox=dict(boxstyle='round,pad=0.25', facecolor='white',
                          edgecolor=color, alpha=0.92),
                zorder=4,
                path_effects=[pe.withStroke(linewidth=2, foreground='white')])
    else:
        ax.text(mx + nx, my + ny, label,
                ha='center', va='center', fontsize=8.5, fontweight='bold',
                color=color,
                bbox=dict(boxstyle='round,pad=0.25', facecolor='white',
                          edgecolor=color, alpha=0.92),
                zorder=4,
                path_effects=[pe.withStroke(linewidth=2, foreground='white')])


# --- LV boxes ---
for lv, (cx, cy) in positions.items():
    color = LV_COLORS[lv]
    rect = FancyBboxPatch((cx - BOX_W / 2, cy - BOX_H / 2), BOX_W, BOX_H,
                           boxstyle="round,pad=0.012",
                           facecolor=color, edgecolor='white',
                           linewidth=2.5, alpha=0.92, zorder=5)
    ax.add_patch(rect)

    label = display_names[lv]
    ax.text(cx, cy + 0.003, label, ha='center', va='center',
            fontsize=9, fontweight='bold', color='white', zorder=6,
            linespacing=1.05)

    if lv in r_squared:
        r2 = r_squared[lv]
        # R² below the box
        ax.text(cx, cy - BOX_H / 2 - 0.018, f'R²={r2:.3f}',
                ha='center', va='top', fontsize=8, fontweight='bold',
                color=color, zorder=6,
                bbox=dict(boxstyle='round,pad=0.15', facecolor='white',
                          edgecolor=color, alpha=0.8))


# --- Title ---
ax.text(0.5, 1.01,
        'PLS-PM Model 5: Diet → Plasma/Urine AA → AA Retention → Blood → Body',
        ha='center', va='bottom', fontsize=15, fontweight='bold',
        transform=ax.transAxes)

ax.text(0.5, 0.99,
        'N = 116  |  Mode A  |  GoF = 0.399 (large)  |  '
        'Full mediation chain with AA profiles as mediators',
        ha='center', va='bottom', fontsize=8.5, color='grey',
        transform=ax.transAxes)


# --- Centered Model 5 comparison box ---
ax.text(0.5, 0.04,
    'Model 5: Body R²=0.175 | Blood R²=0.090 | GoF=0.399  ★ BEST',
    ha='center', va='top', fontsize=9, color='#333333',
    transform=ax.transAxes, family='monospace',
    bbox=dict(boxstyle='round,pad=0.5', facecolor='#F5F5F5',
          edgecolor='#BBBBBB', alpha=0.9))


# --- Footnote and color legend, centered below comparison ---
ax.text(0.5, 0.015,
        '* |β| > 0.10    ** |β| > 0.20    *** |β| > 0.30    |    Arrow width ∝ |β|',
        ha='center', va='top', fontsize=8, color='grey',
        transform=ax.transAxes)

legend_elements = [
    mpatches.Patch(facecolor='#1565C0', alpha=0.7, label='Positive path (β > 0)'),
    mpatches.Patch(facecolor='#C62828', alpha=0.7, label='Negative path (β < 0)'),
]
ax.legend(handles=legend_elements, loc='lower center', fontsize=8,
          frameon=True, fancybox=True, shadow=True,
          bbox_to_anchor=(0.5, -0.03), borderaxespad=0, ncol=2)

plt.savefig(os.path.join(FIG_DIR, 'fig18_plspm_model5_path_diagram.png'),
            dpi=300, bbox_inches='tight')
print(f"Saved: {os.path.join(FIG_DIR, 'fig18_plspm_model5_path_diagram.png')}")
plt.close()
