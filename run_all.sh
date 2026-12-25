#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

python derivation/verify_resummed_limits.py
python numerical/validate_resummation.py
python resummation/run_all.py
python theory-innovation/validation/verify_theory.py
bash review/sources/run_verification.sh
