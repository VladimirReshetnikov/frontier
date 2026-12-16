#!/usr/bin/env bash
set -euo pipefail
package_dir="$(cd -- "$(dirname -- "$0")" && pwd)"
cd -- "$package_dir"
mkdir -p checks data
python3 code/verify.py --output checks/finite_results.json
python3 code/certify_prefix.py --output-dir data
python3 code/edit_certificate.py data/pi_binary_65536.txt --output checks/edit_certificates.json
python3 code/resonances.py --output checks/resonances.json
