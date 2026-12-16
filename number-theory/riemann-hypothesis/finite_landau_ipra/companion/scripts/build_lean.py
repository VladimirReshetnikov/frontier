#!/usr/bin/env python3
"""Build only the import closure of the selected iPRA companion module.

Source files are immutable. All .oleans and full logs go to --output.
This script never imports or builds the ordinary-mathematics GRH blueprint.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--mathlib", type=Path, required=True)
    parser.add_argument("--lean", type=Path, required=True)
    parser.add_argument("--companion", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("targets", nargs="+")
    args = parser.parse_args()
    # Lean runs with each source root as cwd, so all user-supplied paths must
    # be resolved before launching it. This also supports an extracted
    # archive's relative --companion and --output paths.
    for key in ("repo", "mathlib", "lean", "companion", "output"):
        setattr(args, key, getattr(args, key).resolve())
    args.output.mkdir(parents=True, exist_ok=True)
    logs = args.output / "logs"
    logs.mkdir(exist_ok=True)
    roots = [args.companion, args.repo / "pra/Derivations/Lean",
             args.repo / "pra/ConciseIPRA/Lean"]
    libraries = [args.output, args.mathlib / ".lake/build/lib/lean"]
    libraries += sorted(args.mathlib.glob(".lake/packages/*/.lake/build/lib/lean"))
    env = os.environ.copy()
    env["LEAN_PATH"] = os.pathsep.join(map(str, libraries))
    graph: dict[str, tuple[Path, Path, list[str]]] = {}
    external = set()

    def add(module: str) -> None:
        if module in graph or module in external:
            return
        rel = Path(module.replace(".", "/") + ".lean")
        found = next(((r, r / rel) for r in roots if (r / rel).is_file()), None)
        if found is None:
            external.add(module)
            return
        root, source = found
        content = source.read_text()
        imports = []
        for line in content.splitlines():
            if line.startswith("import "):
                imports.extend(line[7:].split())
        graph[module] = (root, source, imports)
        for dependency in imports:
            add(dependency)

    for target in args.targets:
        add(target)
    order = []
    done = set()
    visiting = set()

    def visit(module: str) -> None:
        if module in done or module not in graph:
            return
        if module in visiting:
            raise RuntimeError("Import cycle: " + module)
        visiting.add(module)
        for dependency in graph[module][2]:
            visit(dependency)
        visiting.remove(module)
        done.add(module)
        order.append(module)

    for target in args.targets:
        visit(target)
    version = subprocess.check_output([str(args.lean), "--version"], text=True).strip()
    report = {"version": version, "targets": args.targets,
              "external": sorted(external), "modules": [], "success": False}
    report_path = args.output / ("build_" + "_".join(args.targets) + ".json")
    print(json.dumps({"version": version, "local_modules": len(order),
                      "targets": args.targets, "external_modules": len(external)}), flush=True)
    for index, module in enumerate(order, 1):
        root, source, imports = graph[module]
        obj = args.output / (module.replace(".", "/") + ".olean")
        stamp = obj.with_suffix(".source-sha256")
        digest = hashlib.sha256(source.read_bytes()).hexdigest()
        # Only reuse outputs produced by this script for the same source and
        # with no dependency newer than the output.
        dependencies = [args.output / (d.replace(".", "/") + ".olean")
                        for d in imports if d in graph]
        reusable = obj.exists() and stamp.exists() and stamp.read_text() == digest
        if reusable:
            reusable = all(p.exists() and p.stat().st_mtime <= obj.stat().st_mtime
                           for p in dependencies)
        if reusable:
            report["modules"].append({"module": module, "cached": True, "sha256": digest})
            continue
        obj.parent.mkdir(parents=True, exist_ok=True)
        log_path = logs / (module.replace(".", "_") + ".log")
        started = time.monotonic()
        command = [str(args.lean), "-o", str(obj), str(source.relative_to(root))]
        with log_path.open("w") as log:
            proc = subprocess.run(command, cwd=root, env=env, stdout=log,
                                  stderr=subprocess.STDOUT)
        duration = round(time.monotonic() - started, 3)
        entry = {"module": module, "cached": False, "sha256": digest,
                 "exit_code": proc.returncode, "seconds": duration,
                 "log": str(log_path)}
        report["modules"].append(entry)
        report_path.write_text(json.dumps(report, indent=2) + "\n")
        print(f"[{index}/{len(order)}] {module}: rc={proc.returncode} {duration}s", flush=True)
        if proc.returncode:
            print(log_path.read_text()[-16000:], flush=True)
            return proc.returncode
        if re.search(r"\bsorryAx\b|\bdeclaration uses 'sorry'\b", log_path.read_text()):
            print("Unexpected sorry dependency in " + module, flush=True)
            return 2
        stamp.write_text(digest)
    report["success"] = True
    report_path.write_text(json.dumps(report, indent=2) + "\n")
    print("BUILD SUCCEEDED: " + str(report_path), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
