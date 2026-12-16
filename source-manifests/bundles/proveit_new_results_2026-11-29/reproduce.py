#!/usr/bin/env python3
"""Build the supplied papers and/or rerun finite checks. No network calls."""
from __future__ import annotations

import argparse
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
PAPERS = (
    (ROOT, "research_overview", "Overview and reading guide"),
    (ROOT / "abelian_saturation", "abelian_saturation", "Exact abelian Euler-factor saturation"),
    (ROOT / "tauberian_sharpness", "tauberian_sharpness", "Sharp spectral inversion rates"),
    (ROOT / "symplectic_trichotomy", "symplectic_trichotomy", "Finite-field detection trichotomy"),
)


def run(command: list[str], folder: Path) -> None:
    print(f"Running {command[0]} in {folder.name}", flush=True)
    subprocess.run(command, cwd=folder, check=True)


def merge() -> None:
    from pypdf import PdfWriter
    writer = PdfWriter()
    for folder, name, title in PAPERS:
        writer.append(str(folder / (name + ".pdf")), outline_item=title, import_outline=True)
    writer.add_metadata({
        "/Title": "Three exact results developed from ProveIt",
        "/Author": "Research developed with OpenAI",
        "/Subject": "Complete proofs, repository-relative contributions, and reproducible checks",
    })
    with (ROOT / "research_results.pdf").open("wb") as stream:
        writer.write(stream)
    print("Wrote research_results.pdf", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdfs", action="store_true", help="compile all four TeX sources twice, then merge")
    parser.add_argument("--merge-only", action="store_true", help="merge the PDFs already present")
    parser.add_argument("--checks", action="store_true", help="run all finite exact checks")
    parser.add_argument("--diagnostics", action="store_true", help="run cycle checks and seeded Monte Carlo diagnostics")
    args = parser.parse_args()
    if not any(vars(args).values()):
        parser.print_help()
        return
    if (args.checks or args.diagnostics) and not __debug__:
        parser.error("Run without Python -O: checks use assertions.")
    if args.pdfs:
        if not shutil.which("pdflatex"):
            parser.error("pdflatex is required; install a TeX distribution first.")
        for folder, name, _ in PAPERS:
            for _pass in range(2):
                run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", name + ".tex"], folder)
    if args.pdfs or args.merge_only:
        merge()
    if args.checks:
        run([sys.executable, "check_exact_histograms.py"], ROOT / "abelian_saturation")
        run([sys.executable, "check_pulse.py"], ROOT / "tauberian_sharpness")
        run([sys.executable, "verify_trichotomy.py", "--exact-only", "--output", "verification_exact_rerun.json"], ROOT / "symplectic_trichotomy")
    if args.diagnostics:
        run([sys.executable, "verify_trichotomy.py", "--output", "verification_diagnostics_rerun.json"], ROOT / "symplectic_trichotomy")


if __name__ == "__main__":
    main()
