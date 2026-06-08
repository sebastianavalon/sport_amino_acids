#!/usr/bin/env bash
# Purpose: Reproduce the amino-acid analysis workflow.
# Usage: bash run_reproduce.sh

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

python3 scripts/amino_acids/prep_amino.py   --plasma data/raw/amino_acids/osocze_mix.xlsx   --urine data/raw/amino_acids/mocz_mix.xlsx   --outdir scripts/integration

cp scripts/integration/mocz__A_wide__log10.tsv scripts/integration/mocz__A_wide__log10.txt
cp scripts/integration/osocze__A_wide__log10.tsv scripts/integration/osocze__A_wide__log10.txt
cp data/raw/blood_body/KREW* scripts/integration/
cp data/raw/blood_body/SECA.txt scripts/integration/

python3 scripts/integration/pipeline.py
Rscript scripts/integration/mixed_models.R
python3 scripts/integration/run_plspm_full.py
