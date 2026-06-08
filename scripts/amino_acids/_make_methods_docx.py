#!/usr/bin/env python3
# Purpose: Build the methods DOCX document.
# Usage: see README.md.

from docx import Document
from docx.shared import Pt, RGBColor, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH

doc = Document()

for section in doc.sections:
    section.top_margin    = Cm(2.5)
    section.bottom_margin = Cm(2.5)
    section.left_margin   = Cm(3.0)
    section.right_margin  = Cm(2.5)

style = doc.styles['Normal']
style.font.name = 'Times New Roman'
style.font.size = Pt(12)

def h1(doc, text):
    p = doc.add_heading(text, level=1)
    for run in p.runs:
        run.font.name = 'Times New Roman'
        run.font.bold = True
        run.font.color.rgb = RGBColor(0, 0, 0)
        run.font.size = Pt(12)
    p.paragraph_format.space_before = Pt(14)
    p.paragraph_format.space_after  = Pt(4)

def h2(doc, text):
    p = doc.add_heading(text, level=2)
    for run in p.runs:
        run.font.name = 'Times New Roman'
        run.font.bold = True
        run.font.color.rgb = RGBColor(0, 0, 0)
        run.font.size = Pt(12)
    p.paragraph_format.space_before = Pt(10)
    p.paragraph_format.space_after  = Pt(3)

def para(doc, text):
    p = doc.add_paragraph(text)
    p.paragraph_format.alignment   = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.space_after = Pt(6)
    for run in p.runs:
        run.font.name = 'Times New Roman'
        run.font.size = Pt(12)
    return p

def bullet(doc, text):
    p = doc.add_paragraph(style='List Bullet')
    run = p.add_run(text)
    run.font.name = 'Times New Roman'
    run.font.size = Pt(12)
    p.paragraph_format.left_indent  = Cm(1.0)
    p.paragraph_format.space_after  = Pt(2)

# ══════════════════════════════════════════════════════════════
h1(doc, 'Statistical Analysis')

# ── 1. Data ──
h2(doc, '1. Data and pre-processing')
para(doc,
    'Amino acid concentrations were measured in plasma and urine samples '
    'collected at three time points (week 0 — baseline, week 4, week 8) from '
    'participants assigned to one of four supplementation groups (WPC, RPI, PPI, MIX). '
    'All concentration values were log\u2081\u2080-transformed prior to analysis. '
    'Values below the limit of detection reported as <X were substituted by X/2. '
    'Missing values were excluded listwise for each analysis.')

# ── 2. Derived variables ──
h2(doc, '2. Derived variables')
para(doc,
    'Three derived metrics were computed per participant, supplement group, '
    'amino acid and sample type:')
bullet(doc, '\u03941\u2009=\u2009log\u2081\u2080(week\u00a04)\u2009\u2212\u2009log\u2081\u2080(week\u00a00) — change from baseline to week 4.')
bullet(doc, '\u03948\u2009=\u2009log\u2081\u2080(week\u00a08)\u2009\u2212\u2009log\u2081\u2080(week\u00a00) — change from baseline to week 8.')
bullet(doc,
    'AUC(0\u20138)\u2009=\u2009[(C\u2080\u2009+\u2009C\u2084)/2]\u2009\u00d7\u20094\u2009+\u2009[(C\u2084\u2009+\u2009C\u2088)/2]\u2009\u00d7\u20094 '
    '— area under the concentration\u2013time curve by the trapezoidal rule. '
    'AUC was computed only for participants with complete data at all three time points.')
para(doc,
    'Five functional amino acid groups and a total amino acid sum were additionally '
    'computed: BCAA (Leucine, Isoleucine, Valine), AAA (Phenylalanine, Tyrosine, '
    'Tryptophan), Urea Cycle (Arginine, Ornithine, Citrulline), Sulfur-containing '
    '(Methionine, Taurine), Glutamate Family (Glutamic acid, Glutamine, Aspartic acid), '
    'and TotalAA (sum of all measured amino acids).')

# ── 3. Group comparisons ──
h2(doc, '3. Comparison between supplementation groups')
para(doc,
    'Differences in \u03941, \u03948 and AUC(0\u20138) among the four supplementation '
    'groups were assessed by the Kruskal\u2013Wallis H test. Resulting p-values were '
    'adjusted for multiple comparisons using the Benjamini\u2013Hochberg false discovery '
    'rate (FDR) procedure. Adjusted p-values (q-values) below 0.05 were considered '
    'statistically significant.')

# ── 4. Radar charts ──
h2(doc, '4. Amino acid profile visualisations (radar charts)')
para(doc,
    'Three radar (spider) charts were constructed to visualise the amino acid profiles. '
    'In all figures, amino acids were arranged into seven biochemical functional '
    'groups (aliphatic non-polar, sulfur-containing, polar uncharged, aromatic, basic, '
    'acidic, non-standard derivatives), each indicated by a colour-coded background '
    'sector and by the colour of the spoke label.')
para(doc,
    'Figure\u00a01 presents the exploratory amino acid profile for plasma. '
    'Three lines are drawn on the same chart, corresponding to '
    'week\u00a00 (baseline; solid blue), week\u00a04 (dashed teal), and week\u00a08 '
    '(solid red). Each line represents the grand mean of log\u2081\u2080 concentration '
    'across all participants and supplementation groups at the respective time point; '
    'shaded bands indicate \u00b1\u2009SEM. '
    'The radial offset ensuring all values remain non-negative was calculated jointly '
    'across all three time points so that inter-week differences are directly comparable. '
    'No inferential statistics are displayed in this figure.')
para(doc,
    'Figure\u00a02 presents an analogous exploratory chart for urine, constructed '
    'using the same procedure and colour conventions as Figure\u00a01.')
para(doc,
    'Figure\u00a03 presents the mean\u00a0\u00b1\u00a0SEM of \u03948 '
    '(log-fold-change, week\u00a08\u00a0\u2212\u00a0week\u00a00) for both plasma '
    'and urine simultaneously. For each amino acid and each sample type separately, '
    'a one-sample Wilcoxon signed-rank test (two-sided; minimum n\u2009=\u20095 '
    'paired observations) was used to assess whether the mean \u03948 differed '
    'significantly from zero. P-values were not adjusted for multiple comparisons; '
    'results are exploratory. Significance is indicated by markers placed at the '
    'spoke tips:')
bullet(doc, '\u00b7   p\u2009<\u20090.10 — trend')
bullet(doc, '*    p\u2009<\u20090.05')
bullet(doc, '**   p\u2009<\u20090.01')
bullet(doc, '***  p\u2009<\u20090.001')
para(doc,
    'Inner-ring markers correspond to plasma; outer-ring markers correspond to urine.')

# ── 5. Correlations ──
h2(doc, '5. Correlation analyses')
para(doc,
    'Pearson correlation coefficients were computed between same-named amino acids '
    'in plasma and urine at baseline (week\u00a00), and in a full cross-correlation '
    'matrix (all plasma AAs vs all urine AAs). '
    'Correlations between amino acid sums (BCAA, EAA, total AA) and body composition '
    'parameters (SECA bioimpedance: BMI, fat-free mass, skeletal muscle mass, phase '
    'angle, ECW/TBW ratio, visceral fat) as well as blood biochemistry markers '
    '(cholesterol, triglycerides, HDL, LDL, albumin, total protein, creatinine, '
    'uric acid, liver enzymes, CRP) were calculated at baseline.')

# ── 6. PLS-PM ──
h2(doc, '6. Partial Least Squares Path Modelling (PLS-PM)')
para(doc,
    'Structural relationships between the supplementation protocol, amino acid profiles, '
    'body composition, and blood biochemistry were examined using Partial Least Squares '
    'Path Modelling (PLS-PM). The model comprised five latent variables: Diet (exogenous), '
    'Plasma Amino Acids, Urine Amino Acids, Body Composition, and Blood Biochemistry '
    '(endogenous). The hypothesised path structure was: '
    'Diet \u2192 Plasma AA \u2192 Urine AA, Diet \u2192 Body Composition \u2192 Blood Biochemistry, '
    'and Diet \u2192 Blood Biochemistry.')
para(doc,
    'The outer (measurement) model used reflective blocks. '
    'Manifest variables per block were: '
    'Diet \u2014 dummy-coded supplement group; '
    'Plasma AA \u2014 BCAA, EAA, NEAA, and Total AA sums (log\u2081\u2080) plus individual '
    'concentrations of Leucine, Isoleucine, Valine, Glutamine, Alanine, and Glycine in plasma; '
    'Urine AA \u2014 identical variables measured in urine; '
    'Body Composition \u2014 relative fat mass, skeletal muscle mass (SMM), phase angle, '
    'ECW/TBW ratio, visceral fat, and waist circumference; '
    'Blood Biochemistry \u2014 cholesterol, HDL, LDL, triglycerides, albumin, '
    'creatinine, uric acid, and CRP.')
para(doc,
    'Model fit was evaluated by the coefficient of determination (R\u00b2) for each '
    'endogenous latent variable and by the bootstrapped path coefficients. '
    'Outer model quality was assessed by indicator loadings. '
    'Five model variants were estimated to examine the robustness of the path structure '
    'and to test alternative causal orderings (e.g., reversed Blood \u2192 Body path, '
    'inclusion of an AA Retention block). '
    'PLS-PM was implemented in Python using a custom iterative PLS algorithm with '
    'standardised manifest variables.')

# ── 7. Software ──
h2(doc, '7. Software')
para(doc,
    'All analyses were performed in Python\u00a03 using the following libraries: '
    'pandas (data management), numpy (numerical computation), '
    'scipy.stats (Kruskal\u2013Wallis, Wilcoxon signed-rank), '
    'and matplotlib / seaborn (visualisation). '
    'FDR correction was implemented according to Benjamini and Hochberg (1995). '
    'Parallel analyses and data integration were additionally conducted in R.')

import os
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'methods.docx')
doc.save(out)
print(f'Saved \u2192 {out}')
