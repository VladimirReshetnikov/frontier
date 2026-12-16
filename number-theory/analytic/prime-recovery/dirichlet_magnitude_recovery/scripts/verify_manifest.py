#!/usr/bin/env python3
"""Verify the delivered file hashes; no network, no mutations."""
from hashlib import sha256
from pathlib import Path
import sys
root = Path(__file__).resolve().parents[1]
failures = []
count = 0
for line in (root / "SHA256SUMS").read_text().splitlines():
    expected, name = line.split("  ", 1)
    path = root / name
    if not path.is_file():
        failures.append(f"Missing: {name}")
        continue
    observed = sha256(path.read_bytes()).hexdigest()
    count += 1
    if observed != expected:
        failures.append(f"Changed: {name}")
for line in failures:
    print(line)
print(f"Checked {count} files; {len(failures)} failures.")
sys.exit(bool(failures))

