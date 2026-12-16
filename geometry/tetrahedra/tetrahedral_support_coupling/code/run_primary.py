#!/usr/bin/env python3
"""Build and rerun the entire 125-case primary exact verification.

Usage: python code/run_primary.py --workers 9
No third-party Python packages are required. Requires a C++17 compiler
supporting __int128 (GCC or Clang). Assertions remain enabled.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse
import hashlib
import json
import subprocess
import time

ROOT = Path(__file__).resolve().parent.parent


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--compiler", default="g++")
    ap.add_argument("--output", type=Path, default=ROOT / "verification" / "rerun")
    args = ap.parse_args()
    assert 1 <= args.workers <= 125
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    build = ROOT / "build"
    build.mkdir(exist_ok=True)
    source = ROOT / "code" / "verify_contacts.cpp"
    exe = build / "verify_contacts"
    compile_command = [args.compiler, "-O3", "-std=c++17", str(source), "-o", str(exe)]
    subprocess.run(compile_command, check=True)
    # Preserve the recorded partition even when fewer workers are requested.
    ranges = [(j, min(j + 14, 125)) for j in range(0, 125, 14)]
    params = ["163", "100", "16929", "8192", "16929"]
    started = time.time()
    manifest = {
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "compiler_command": compile_command,
        "compiler_version": subprocess.check_output([args.compiler, "--version"], text=True),
        "parameters": params, "ranges": ranges, "started_unix": started,
    }

    def run(ab):
        a, b = ab
        log = out / f"cases_{a:03}_{b:03}.log"
        with log.open("w") as f:
            result = subprocess.run([str(exe), str(a), str(b), *params], stdout=f, stderr=subprocess.STDOUT)
        record = {"start": a, "end": b, "returncode": result.returncode,
                  "log": log.name, "sha256": hashlib.sha256(log.read_bytes()).hexdigest()}
        print(json.dumps(record), flush=True)
        return record

    (out / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        records = [f.result() for f in as_completed([pool.submit(run, ab) for ab in ranges])]
    manifest["results"] = sorted(records, key=lambda r: r["start"])
    manifest["seconds"] = time.time() - started
    (out / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    if not all(r["returncode"] == 0 for r in records):
        raise SystemExit("FAIL: at least one range remains unproved; inspect its log")
    subprocess.run(["python3", str(ROOT / "code" / "check_records.py"), str(out)], check=True)


if __name__ == "__main__":
    main()
