#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
python3 code/certify_pi_edits.py
python3 code/check_edit_lemma.py --output checks/edit_lemma_checks.json
python3 code/check_bbp.py
