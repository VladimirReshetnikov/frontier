#!/usr/bin/env python3
"""Build and replay the complete primary proof; assertions remain enabled."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse
import hashlib
import json
import subprocess
import time

ROOT = Path(__file__).resolve().parent.parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--compiler", default="g++")
    parser.add_argument("--output", type=Path, default=ROOT / "verification" / "replayed")
    args = parser.parse_args()
    assert 1 <= args.workers <= 125
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise SystemExit("Choose an empty output directory; previous records are preserved")
    build = ROOT / "build"
    build.mkdir(exist_ok=True)
    source = ROOT / "code" / "verify_contacts.cpp"
    exe = build / "verify_contacts"
    command = [args.compiler, "-O3", "-std=c++17", str(source), "-o", str(exe)]
    subprocess.run(command, check=True)
    params = ["327", "200", "16922", "8192", "16922"]
    ranges = [(j, min(j + 5, 125)) for j in range(0, 125, 5)]
    started = time.time()
    manifest = {"source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                "compiler_command": command,
                "compiler_version": subprocess.check_output([args.compiler, "--version"], text=True),
                "parameters": params, "ranges": ranges, "started_unix": started, "results": []}
    destination = out / "run_manifest.json"
    destination.write_text(json.dumps(manifest, indent=2) + "\n")

    def run(bounds):
        a, b = bounds
        log = out / f"cases_{a:03}_{b:03}.log"
        with log.open("w") as stream:
            proc = subprocess.run([str(exe), str(a), str(b), *params], stdout=stream, stderr=subprocess.STDOUT)
        return {"start": a, "end": b, "returncode": proc.returncode, "log": log.name,
                "sha256": hashlib.sha256(log.read_bytes()).hexdigest()}

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for future in as_completed([pool.submit(run, bounds) for bounds in ranges]):
            record = future.result()
            manifest["results"].append(record)
            manifest["seconds"] = time.time() - started
            destination.write_text(json.dumps(manifest, indent=2) + "\n")
            print(json.dumps(record), flush=True)
    manifest["results"].sort(key=lambda x: x["start"])
    destination.write_text(json.dumps(manifest, indent=2) + "\n")
    if any(x["returncode"] != 0 for x in manifest["results"]):
        raise SystemExit("INCOMPLETE: at least one range failed; no universal theorem is established by this run")
    subprocess.run(["python3", str(ROOT / "code" / "check_records.py"), str(out),
                    "--output", str(out / "summary.json")], check=True)


if __name__ == "__main__":
    main()
