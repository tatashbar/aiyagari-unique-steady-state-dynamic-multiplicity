#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 PYTHONINTMAXSTRDIGITS=0
cd cert_worker
python3 -B verify_finite_cycle.py --self-test
python3 -B verify_finite_cycle.py exact_spell_large_independent.json --summary
python3 -B rebuild_main_certificate.py
python3 -B exact_spell_jacobian.py exact_spell_large_independent.json
python3 -B exact_stationary_uniqueness.py exact_spell_large_independent.json
cd ../search_worker
python3 -B independent_large_cycle_audit.py
python3 -B stationary_partition_descartes.py
cd ../analytic_and_independent
python3 -B stationary_unique_large.py
cd ../root
python3 -B spell_sign_audit.py
cd ..
python3 -B second.py
