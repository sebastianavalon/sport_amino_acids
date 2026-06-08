#!/usr/bin/env python3
# Purpose: Draw the base PLS-PM path diagram.
# Usage: see README.md.

"""
PLS-PM Path Diagram — Publication-quality visualization
"""

import os
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import matplotlib.patheffects as pe

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'output')
FIG_DIR  = os.path.join(DATA_DIR, 'figures')

with open(os.path.join(DATA_DIR, 'plspm_results.json')) as f:
    results = json.load(f)

# ============================================================
# PATH DIAGRAM
# ============================================================

# Latent variable positions (x, y)
positions = {
    'diet':               (0.12, 0.55),
    'plasma_aa':          (0.45, 0.82),
    'urine_aa':           (0.82, 0.82),
    'body_composition':   (0.45, 0.22),
    'blood_biochemistry': (0.82, 0.22),
}

# Display names
display_names = {
    'diet':               'Diet\n(Supplement)',
    'plasma_aa':          'Plasma\nAmino Acids',
    'urine_aa':           'Urine\nAmino Acids',
    'body_composition':   'Body\nComposition',
    'blood_biochemistry': 'Blood\nBiochemistry',
}

# R² values
r_squared = {
    'blood_biochemistry': 0.2075,
    'body_composition':   0.0087,
    'plasma_aa':          0.0796,
    'urine_aa':           0.1165,
}

# Path coefficients
paths = [
    ('diet', 'plasma_aa',          -0.282),
    ('diet', 'urine_aa',            0.250),
    ('diet', 'body_composition',   -0.093),
    ('diet', 'blood_biochemistry', -0.175),
    ('plasma_aa', 'urine_aa',      0.313),
    ('body_composition', 'blood_biochemistry', 0.405),
]

# Outer model: key loadings per block
outer_loadings = {
    'diet': [('supp_PPI', 0.883), ('supp_RPI', -0.759), ('supp_MIX', -0.012)],
    'plasma_aa': [('Total AA', 0.948), ('EAA', 0.912), ('BCAA', 0.850),
                  ('Leucine', 0.856), ('NEAA', 0.813), ('Glutamine', 0.561)],
    'urine_aa': [('EAA', 0.950), ('BCAA', 0.937), ('Leucine', 0.935),
                 ('Glutamine', 0.902), ('NEAA', 0.889), ('Total AA', 0.672)],
    'body_composition': [('Waist circ.', 0.872), ('Fat mass %', 0.826),
                         ('Visceral fat', 0.783), ('SMM', 0.489),
                         ('ECW/TBW', 0.354), ('Phase angle', 0.163)],
    'blood_biochemistry': [('Cholesterol', 0.958), ('LDL', 0.902),
                           ('Triglycerides', 0.358), ('HDL', 0.335),
                           ('CRP', -0.239), ('Creatinine', 0.198)],
}

# Colors
LV_COLORS = {
    'diet':               '#7E57C2',
    'plasma_aa':          '#EF5350',
    'urine_aa':           '#FFA726',
    'body_composition':   '#42A5F5',
    'blood_biochemistry': '#66BB6A',
}

fig, ax = plt.subplots(figsize=(22, 14))
ax.set_xlim(-0.18, 1.08)
ax.set_ylim(-0.10, 1.08)
ax.set_aspect('equal')
ax.axis('off')

# ---- Manifest indicator box dimensions ----
IND_W = 0.065   # half-width of indicator box
IND_H = 0.022   # half-height of indicator box
IND_BOX_W = IND_W * 2
IND_BOX_H = IND_H * 2

# Helper: store indicator box centres for arrow connections
indicator_centres = {}

# ---- Draw outer model indicators (small boxes around LV) ----
for lv, indicators in outer_loadings.items():
    cx, cy = positions[lv]
    n = len(indicators)
    color = LV_COLORS[lv]

    if lv == 'diet':
        # Column left of Diet, evenly spaced and centered on LV
        total_h = (n - 1) * 0.07
        for i, (name, loading) in enumerate(indicators):
            ix = cx - 0.16
            iy = cy + total_h / 2 - i * 0.07

            rect = FancyBboxPatch((ix - IND_W, iy - IND_H), IND_BOX_W, IND_BOX_H,
                                   boxstyle="round,pad=0.005",
                                   facecolor='#F5F5F5', edgecolor=color,
                                   linewidth=0.8, alpha=0.9)
            ax.add_patch(rect)
            ax.text(ix, iy + 0.005, name, ha='center', va='center',
                    fontsize=7, fontweight='bold', color='#333333')
            ax.text(ix, iy - 0.011, f'({loading:+.3f})', ha='center', va='center',
                    fontsize=6, color='#666666')
            indicator_centres[(lv, i)] = (ix, iy)

            # Arrow from indicator to LV box edge
            ax.annotate('', xy=(cx - 0.065, cy),
                        xytext=(ix + IND_W, iy),
                        arrowprops=dict(arrowstyle='->', color=color, alpha=0.5, lw=0.8))
    else:
        # Top blocks: indicators above; bottom blocks: below
        above = cy > 0.5
        gap = 0.065 if above else 0.065
        start_y = (cy + 0.06 + gap * 0.3) if above else (cy - 0.06 - gap * 0.3)
        step = 0.055 if above else -0.055
        col_spacing = 0.095

        for i, (name, loading) in enumerate(indicators):
            col = i % 3
            row = i // 3
            ix = cx - col_spacing + col * col_spacing
            iy = start_y + row * step

            rect = FancyBboxPatch((ix - IND_W, iy - IND_H), IND_BOX_W, IND_BOX_H,
                                   boxstyle="round,pad=0.004",
                                   facecolor='#FAFAFA', edgecolor=color,
                                   linewidth=0.7, alpha=0.85)
            ax.add_patch(rect)
            ax.text(ix, iy + 0.005, name, ha='center', va='center',
                    fontsize=6.5, fontweight='bold', color='#333333')
            ax.text(ix, iy - 0.010, f'({loading:+.3f})', ha='center', va='center',
                    fontsize=5.5, color='#666666')
            indicator_centres[(lv, i)] = (ix, iy)

            # Arrow from indicator box edge to LV box edge
            if above:
                ax.annotate('', xy=(cx, cy + 0.04),
                            xytext=(ix, iy - IND_H),
                            arrowprops=dict(arrowstyle='->', color=color, alpha=0.4, lw=0.6))
            else:
                ax.annotate('', xy=(cx, cy - 0.04),
                            xytext=(ix, iy + IND_H),
                            arrowprops=dict(arrowstyle='->', color=color, alpha=0.4, lw=0.6))

# ---- Draw path arrows (between LV boxes) ----
BOX_W, BOX_H = 0.12, 0.08

def box_edge(cx, cy, tx, ty):
    """Compute point on box edge in direction of (tx,ty)."""
    dx, dy = tx - cx, ty - cy
    if abs(dx) < 1e-9 and abs(dy) < 1e-9:
        return cx, cy
    # Scale to hit box boundary
    sx = BOX_W / 2 / abs(dx) if abs(dx) > 1e-9 else 1e9
    sy = BOX_H / 2 / abs(dy) if abs(dy) > 1e-9 else 1e9
    s = min(sx, sy)
    return cx + dx * s, cy + dy * s

for pred, dep, coef in paths:
    x1, y1 = positions[pred]
    x2, y2 = positions[dep]

    # Start/end at box edges
    ex1, ey1 = box_edge(x1, y1, x2, y2)
    ex2, ey2 = box_edge(x2, y2, x1, y1)

    lw = 1.0 + abs(coef) * 6
    color = '#1565C0' if coef > 0 else '#C62828'
    alpha = 0.5 + min(abs(coef) * 1.5, 0.5)

    style = "Simple,tail_width={tw},head_width={hw},head_length=6".format(
        tw=lw, hw=lw * 2.5)

    arrow = FancyArrowPatch(
        (ex1, ey1), (ex2, ey2),
        arrowstyle=style,
        color=color, alpha=alpha,
        connectionstyle="arc3,rad=0.04",
        zorder=2,
    )
    ax.add_patch(arrow)

    # Path coefficient label
    mx, my = (ex1 + ex2) / 2, (ey1 + ey2) / 2
    dx, dy = ex2 - ex1, ey2 - ey1
    length = np.sqrt(dx**2 + dy**2)
    if length > 0:
        nx, ny = -dy / length * 0.035, dx / length * 0.035
    else:
        nx, ny = 0, 0.035

    sig = '***' if abs(coef) > 0.3 else ('**' if abs(coef) > 0.2 else ('*' if abs(coef) > 0.1 else ''))
    label = f'β = {coef:+.3f}{sig}'

    ax.text(mx + nx, my + ny, label,
            ha='center', va='center', fontsize=9, fontweight='bold',
            color=color,
            bbox=dict(boxstyle='round,pad=0.3', facecolor='white',
                      edgecolor=color, alpha=0.92),
            zorder=4,
            path_effects=[pe.withStroke(linewidth=2, foreground='white')])

# ---- Draw LV boxes (on top) ----
for lv, (cx, cy) in positions.items():
    color = LV_COLORS[lv]
    rect = FancyBboxPatch((cx - BOX_W/2, cy - BOX_H/2), BOX_W, BOX_H,
                           boxstyle="round,pad=0.012",
                           facecolor=color, edgecolor='white',
                           linewidth=2.5, alpha=0.92, zorder=5)
    ax.add_patch(rect)

    label = display_names[lv]
    ax.text(cx, cy + 0.005, label, ha='center', va='center',
            fontsize=10, fontweight='bold', color='white', zorder=6)

    # R² below/above the box (avoiding indicator zone)
    if lv in r_squared:
        r2 = r_squared[lv]
        if cy > 0.5:
            ry = cy - BOX_H/2 - 0.02
            va = 'top'
        else:
            ry = cy + BOX_H/2 + 0.02
            va = 'bottom'
        ax.text(cx, ry, f'R² = {r2:.3f}',
                ha='center', va=va, fontsize=9, fontweight='bold',
                color=color, zorder=6,
                bbox=dict(boxstyle='round,pad=0.2', facecolor='white',
                          edgecolor=color, alpha=0.8))

# ---- Title ----
ax.text(0.5, 1.05, 'PLS-PM Path Model: Supplement → Amino Acids → Body Composition / Blood',
        ha='center', va='bottom', fontsize=15, fontweight='bold',
        transform=ax.transAxes)

ax.text(0.5, 1.02, 'N = 116 complete observations  |  Formative (Mode A) measurement',
        ha='center', va='bottom', fontsize=9, color='grey',
        transform=ax.transAxes)

# ---- Legend and footnotes (non-overlapping) ----
legend_elements = [
    mpatches.Patch(facecolor='#1565C0', alpha=0.7, label='Positive path (β > 0)'),
    mpatches.Patch(facecolor='#C62828', alpha=0.7, label='Negative path (β < 0)'),
]
ax.legend(handles=legend_elements, loc='lower left', fontsize=9,
          frameon=True, fancybox=True, shadow=True,
          bbox_to_anchor=(0.0, -0.02), borderaxespad=0)

ax.text(0.98, -0.02,
        '* |β| > 0.10    ** |β| > 0.20    *** |β| > 0.30    |    Arrow width ∝ |β|',
        ha='right', va='top', fontsize=8, color='grey',
        transform=ax.transAxes)

plt.savefig(os.path.join(FIG_DIR, 'fig13_plspm_path_diagram.png'), dpi=300, bbox_inches='tight')
print(f"Saved: {os.path.join(FIG_DIR, 'fig13_plspm_path_diagram.png')}")

# ============================================================
# FIG 14: OUTER MODEL — LOADINGS BAR CHART
# ============================================================

fig2, axes = plt.subplots(1, 5, figsize=(22, 6))

for ax2, lv in zip(axes, ['diet', 'plasma_aa', 'urine_aa', 'body_composition', 'blood_biochemistry']):
    indicators = outer_loadings[lv]
    names = [x[0] for x in indicators]
    vals  = [x[1] for x in indicators]
    colors = [LV_COLORS[lv] if v >= 0 else '#E53935' for v in vals]

    y_pos = range(len(names))
    ax2.barh(y_pos, vals, color=colors, alpha=0.85, edgecolor='white')
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(names, fontsize=9)
    ax2.set_xlim(-1.1, 1.1)
    ax2.axvline(0, color='black', linewidth=0.5)
    ax2.axvline(0.7, color='grey', linewidth=0.5, linestyle='--', alpha=0.5)
    ax2.axvline(-0.7, color='grey', linewidth=0.5, linestyle='--', alpha=0.5)
    ax2.set_title(display_names[lv].replace('\n', ' '), fontweight='bold',
                  color=LV_COLORS[lv], fontsize=11)
    ax2.set_xlabel('Loading')
    ax2.grid(axis='x', alpha=0.3)

    for i, v in enumerate(vals):
        ax2.text(v + 0.03 * np.sign(v), i, f'{v:.3f}', va='center',
                 ha='left' if v >= 0 else 'right', fontsize=8)

fig2.suptitle('PLS-PM Outer Model — Indicator Loadings per Latent Variable',
              fontsize=14, fontweight='bold')
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, 'fig14_plspm_outer_loadings.png'), dpi=300, bbox_inches='tight')
print(f"Saved: {os.path.join(FIG_DIR, 'fig14_plspm_outer_loadings.png')}")

plt.close('all')
