"""Optional T57 trusted replay. Invoke with Python 3.10+ from any directory.

The axiom is issued only in a fresh temporary Lean file. No generated
module is installed in the main project. A run fails on any change to the
reviewed code, an incomplete traversal or an unexpected set of axioms.
"""
import argparse
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
IMPORTS = {
    "MixedVolume.lean": "7115ea981df6de3b4c646905d63795d070a8ff36550a433ab52f95f4cc88c014",
    "Normalization.lean": "e120ef7cc745584cbc8c7715b143840903e5c8d5af8966644c05749d3ec93914",
}
HASHES = {
    "partition104.py": "fd54033b8ecd87400598a28ebb70a0f3e5dc1b5efef6f435a13064207e872fb5",
    "Partition104.lean": "85704002b2f328d9af336820044a4c148f5563f784d45b7086d14fe339e0fabe",
}
BASE = {"propext", "Classical.choice", "Quot.sound"}
NS = "EnclosingTetrahedron.T57."
EXTRA = NS + "External.partition104_replay"
PURE = ["reserve_of_partition104", "cubic_target"]
REPORT = ("sign +1   nodes 11731   leaves 5866   depth 28\n"
          "sign -1   nodes 25139   leaves 12570   depth 36\n")

# No certificate text or prover input comes from the checker stdout.
OPTIONAL = """
namespace EnclosingTetrahedron.T57.External

/-- Trusted arithmetic statement for this replay. -/
axiom partition104_replay : Partition104

theorem narrow_box_reserve
    (a : Shape) (ha : a.admissible) (c : Fin 6 → Fin 4) (hc : canonical c)
    (hD : 5 * a.δ ≤ |a.relDet c|) (hδ : 7 / 10 < a.δ)
    (loss : ℝ) (hloss : loss ≤ 63 / 16384) :
    (516 / 5 : ℝ) * a.δ < a.cost - loss :=
  reserve_of_partition104 partition104_replay a ha c hc hD hδ loss hloss

end EnclosingTetrahedron.T57.External
#print axioms EnclosingTetrahedron.T57.External.narrow_box_reserve
"""


def checked_bytes(path, expected):
    data = path.read_bytes().replace(b"\r\n", b"\n")
    digest = sha256(data).hexdigest()
    if digest != expected:
        raise ValueError(f"unreviewed source {path.name} ({digest})")
    print(f"{path.name}  sha256 {digest}", flush=True)
    return data


def source(name):
    return checked_bytes(ROOT / name, HASHES[name])


def audit(log, trusted):
    deps = {}
    for theorem, ax in re.findall(r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]", log):
        if theorem in deps:
            raise ValueError(f"duplicate audit for {theorem}")
        deps[theorem] = {a.strip() for a in ax.split(",")}
    expected = {NS+name: BASE for name in PURE}
    if trusted:
        expected[NS+"External.narrow_box_reserve"] = BASE | {EXTRA}
    if deps != expected:
        raise ValueError(f"unexpected axiom audit {deps!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean-project", type=Path,
                        default=ROOT.parent)
    parser.add_argument("--pure", action="store_true",
                        help="check the pure statements only, with no external assumption")
    args = parser.parse_args()
    project = args.lean_project.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="t57-replay-") as raw:
        work = Path(raw)
        # Elaborate the pinned proposition itself instead of importing an old olean.
        core = checked_bytes(project / "EnclosingTetrahedron" / "Partition104.lean",
                             HASHES["Partition104.lean"])
        for name in PURE:
            core += f"\n#print axioms {NS}{name}\n".encode("utf8")
        if not args.pure:
            for name, digest in IMPORTS.items():
                checked_bytes(project / "EnclosingTetrahedron" / name, digest)
            program = work / "partition104.py"
            program.write_bytes(source("partition104.py"))
            run = subprocess.run([sys.executable, "-I", "-B", str(program)],
                                 cwd=work, text=True, capture_output=True,
                                 timeout=300, check=True)
            if run.stdout != REPORT or run.stderr:
                raise ValueError("unexpected traversal output")
            print(REPORT, end="", flush=True)
            core += OPTIONAL.encode("utf8")
        lean = work / "T57Replay.lean"
        lean.write_bytes(core)
        print("Lean input sha256", sha256(core).hexdigest(), flush=True)
        run = subprocess.run(["lake", "env", "lean", "-j1", "--root="+str(work), str(lean)],
                             cwd=project, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             encoding="utf-8", errors="replace", timeout=900)
        print(run.stdout, end="")
        run.check_returncode()
        audit(run.stdout, not args.pure)
        print("PASS  pure interface only" if args.pure else
              "PASS  conditional results and one externally trusted partition lemma")


if __name__ == "__main__":
    main()
