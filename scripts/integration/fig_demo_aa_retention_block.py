#!/usr/bin/env python3
# Purpose: Draw a demonstration figure for the AA retention block.
# Usage: see README.md.

"""
PLS-PM Model 5 Path Diagram — AA Retention indicators block demo (separate figure)
"""

import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import matplotlib.patheffects as pe

# Output directory
FIG_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'output', 'figures')
os.makedirs(FIG_DIR, exist_ok=True)

# Minimal positions for demo
positions = {
    'aa_retention': (0.5, 0.6),
}

outer_loadings = {
    'aa_retention': [
        ('Leucine', +0.919), ('Glutamine', +0.917), ('Valine', +0.882),
        ('Glycine', +0.833), ('Tryptophan', +0.816), ('Arginine', +0.611),
        ('Taurine', +0.130),
    ],
}

LV_COLORS = {'aa_retention': '#26A69A'}

fig, ax = plt.subplots(figsize=(6, 7))
ax.set_xlim(0.15, 0.85)
ax.set_ylim(0.25, 0.95)
ax.set_aspect('equal')
ax.axis('off')

BOX_W, BOX_H = 0.13, 0.07
IND_W, IND_H = 0.068, 0.020

# Placement for AA Retention indicators (left)
side, offset = 'left', 0.22
cx, cy = positions['aa_retention']
indicators = outer_loadings['aa_retention']
n = len(indicators)
y_shift = -0.09  # Lower block

for i, (name, loading) in enumerate(indicators):
    sp = 0.048
    total_h = (n - 1) * sp
    ix = cx - offset
    iy = cy + total_h / 2 - i * sp + y_shift
    arrow_from = (ix + IND_W, iy)
    arrow_to = (cx - BOX_W / 2, cy)

    rect = FancyBboxPatch((ix - IND_W, iy - IND_H), IND_W * 2, IND_H * 2,
                           boxstyle="round,pad=0.004",
                           facecolor='#FAFAFA', edgecolor=LV_COLORS['aa_retention'],
                           linewidth=0.8, alpha=0.9)
    ax.add_patch(rect)
    ax.text(ix, iy + 0.006, name, ha='center', va='center',
            fontsize=10, fontweight='bold', color='#333333')
    ax.text(ix, iy - 0.010, f'({loading:+.3f})', ha='center', va='center',
            fontsize=8, color='#666666')

    ax.annotate('', xy=arrow_to, xytext=arrow_from,
                arrowprops=dict(arrowstyle='->', color=LV_COLORS['aa_retention'], alpha=0.4, lw=0.7))

# Draw AA Retention box
rect = FancyBboxPatch((cx - BOX_W / 2, cy - BOX_H / 2), BOX_W, BOX_H,
                       boxstyle="round,pad=0.012",
                       facecolor=LV_COLORS['aa_retention'], edgecolor='white',
                       linewidth=2.5, alpha=0.92, zorder=5)
ax.add_patch(rect)
ax.text(cx, cy + 0.003, 'AA Retention\nlog₁₀(Plasma/Urine)', ha='center', va='center',
        fontsize=12, fontweight='bold', color='white', zorder=6,
        linespacing=1.05)

plt.savefig(os.path.join(FIG_DIR, 'fig_demo_aa_retention_block.png'), dpi=300, bbox_inches='tight')
print(f"Saved: {os.path.join(FIG_DIR, 'fig_demo_aa_retention_block.png')}")
plt.close()
