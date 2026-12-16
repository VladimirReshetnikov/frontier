#!/bin/sh
set -eu
cd "$(dirname "$0")"
for script in check.py critical.py tail.py heights.py
do
    echo "--- $script ---"
    python3 -B "$script"
done
