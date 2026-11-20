#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
mkdir -p reports
python -m pytest -q tests 2>&1 | tee reports/tests.txt
python scripts/make_demo.py --outdir data/demo
python -m isenmc_m1.cli check configs/demo_netcdf.yaml > reports/demo_netcdf_check.json
python -m isenmc_m1.cli prepare configs/demo_netcdf.yaml > reports/demo_netcdf_prepare.json
python -m isenmc_m1.cli prepare configs/demo_dat.yaml > reports/demo_dat_prepare.json
python scripts/verify_outputs.py
