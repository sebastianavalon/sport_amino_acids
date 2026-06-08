# sport_amino_acids

Reproducible analysis package for a sports nutrition amino-acid study. The repository contains raw input files, processing scripts, intermediate tables, final figures, and manuscript-ready DOCX sections.

## Repository layout

- `data/raw/` contains amino-acid, blood biochemistry, and body-composition source files.
- `data/intermediate/` contains generated TSV/TXT tables used by downstream scripts.
- `scripts/amino_acids/` contains amino-acid preprocessing, AUC, and spider-plot scripts.
- `scripts/grouping/` contains amino-acid functional-group processing.
- `scripts/integration/` contains the integrated pipeline, mixed models, visualizations, and PLS-PM scripts.
- `results/final/` contains the corrected final outputs, mixed-model figures, PLS-PM figures, CSV results, and manuscript-ready DOCX files.
- `manuscript/` contains generated methods/results documents.

## Main workflow

Run commands from the repository root. The recommended route is the wrapper below, which prepares intermediate files and then runs the integrated pipeline, mixed models, and PLS-PM analysis.

```bash
bash run_reproduce.sh
```

The underlying steps are: prepare amino-acid TSV files, build the integrated analytic table, run linear mixed models with Tukey post-hoc summaries, and run the final PLS-PM analysis.

## Corrected source values

The final mixed-model analysis was rerun after correcting three decimal-entry errors: urine `participant_09`, week 8, arginine `109.0401961 -> 1.09`; urine `participant_09`, week 8, ornithine `27.60980392 -> 2.76`; plasma `participant_27`, week 8, taurine `477.61 -> 95.4`. High urine taurine values were not changed.

## Key outputs

The publication-ready narrative files are:

- `results/final/plspm_publication_sections.docx`
- `results/final/mixed_models_publication_sections.docx`

The main statistical outputs are:

- `results/final/mixed_models_full_results.csv`
- `results/final/mixed_models_trending.csv`
- `results/final/mixed_*_trending.png`
- `results/final/fig18_plspm_model5_path_diagram.png`
- `results/final/fig18b_plspm_model5_outer_loadings.png`

## Software

Python scripts were run with Python 3 and common scientific packages. Mixed models were run in R with `lme4`, `lmerTest`, `emmeans`, `multcomp`, `multcompView`, `ggplot2`, `patchwork`, `dplyr`, `tidyr`, and `broom`.
