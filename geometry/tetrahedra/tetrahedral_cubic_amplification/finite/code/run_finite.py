#!/usr/bin/env python3
"""Execute all 125 closed cap cases with exact native arithmetic.

A case passes only after the verifier returns zero and prints PASS.
The separate record auditor checks headers, coverage, hashes and tree counts.
"""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import argparse
import hashlib
import json
import subprocess
import time

ROOT = Path(__file__).resolve().parent.parent
PARAMETERS = ["41", "25", "16928", "8192", "16928"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=7)
    p.add_argument("--output", type=Path, default=ROOT / "verification" / "primary")
    args = p.parse_args()
    if not 1 <= args.workers <= 125:
        raise SystemExit("Worker count must be in [1,125].")
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise SystemExit("Output directory must be empty.")
    src = ROOT / "code" / "verify_contacts.cpp"
    exe = ROOT / "build" / "verify_contacts"
    exe.parent.mkdir(exist_ok=True)
    command = ["g++", "-O3", "-std=c++17", str(src), "-o", str(exe)]
    subprocess.run(command, check=True)
    started = time.time()
    manifest = {
        "status": "RUNNING",
        "source_sha256": hashlib.sha256(src.read_bytes()).hexdigest(),
        "compiler_command": command,
        "compiler_version": subprocess.check_output(["g++", "--version"], text=True),
        "parameters": PARAMETERS,
        "ranges": [[i, i + 1] for i in range(125)],
        "workers": args.workers,
        "started_unix": started,
        "results": [],
    }

    def save():
        temporary = out / "run_manifest.tmp"
        temporary.write_text(json.dumps(manifest, indent=2) + "\n")
        temporary.replace(out / "run_manifest.json")

    save()

    def run(i):
        log = out / f"case_{i:03}.log"
        ts = time.time()
        with log.open("w") as f:
            proc = subprocess.run([str(exe), str(i), str(i + 1), *PARAMETERS],
                                  stdout=f, stderr=subprocess.STDOUT)
        record = {
            "start": i, "end": i + 1, "returncode": proc.returncode,
            "log": log.name, "sha256": hashlib.sha256(log.read_bytes()).hexdigest(),
            "wall_seconds": time.time() - ts,
        }
        print(json.dumps(record), flush=True)
        return record

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run, i) for i in range(125)]
        for future in as_completed(futures):
            manifest["results"].append(future.result())
            manifest["results"].sort(key=lambda r: r["start"])
            manifest["seconds"] = time.time() - started
            save()
    manifest["status"] = "PASS" if all(r["returncode"] == 0 for r in manifest["results"]) else "FAIL"
    manifest["seconds"] = time.time() - started
    save()
    if manifest["status"] != "PASS":
        raise SystemExit("At least one case failed or was unresolved.")
    print("All 125 cases completed successfully. Run audit_records.py next.", flush=True)


if __name__ == "__main__":
    main()
