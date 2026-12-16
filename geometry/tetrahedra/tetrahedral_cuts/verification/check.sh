#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 examples.py
sh sym.sh "${1:-7}"
sh run.sh "${1:-7}"
