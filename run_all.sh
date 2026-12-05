#!/usr/bin/env bash
# Rebuild every table and figure from data/raw (+ data/external for VIX/DXY). About 1 minute.
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c data/CHECKSUMS.sha256 --quiet
[ -f data/external/fred_VIXCLS_monthly_eop.csv ] || python src/global_data.py --fetch
python src/figures_background.py
python src/step1_structural_break.py
python src/step2_passthrough.py
python src/step3_asymmetry.py
python audit/data_checks.py
python audit/replicate_manuscript.py
python src/step4_robustness.py > results/robustness/step4_log.txt
python src/paper_tables.py > results/paper_tables.txt
python -m pytest -q tests
