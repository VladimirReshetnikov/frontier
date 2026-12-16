#!/usr/bin/env python3
"""Create a source-level declaration inventory of the relevant PRA interfaces.

This is a lexical inventory, not a Lean elaborator dependency extractor.
It retains exact source declarations and verified line numbers; no claim is
made that a name occurrence is a kernel dependency. Standard-library only.
"""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

parser = argparse.ArgumentParser()
parser.add_argument("repository", type=Path)
parser.add_argument("output", type=Path)
args = parser.parse_args()
root = args.repository.resolve()
base = root / "pra/Derivations/Lean/IPRADerivations/AnalyticNumberTheory/GRH"
prefixes = ("TerminalJoin", "TerminalScalarReduction", "ShortSideCap", "SpreadSelection",
            "SpreadDecayLog", "SpreadWeightLog", "EffectiveIndexPayment")
files = sorted(p for p in (base/"Completion").glob("*.lean") if p.name.startswith(prefixes))
files += [base/"Terminal/Comparison/TerminalLongFormBudget.lean",
          base/"Terminal/Comparison/TerminalSignedComparison.lean",
          base/"Terminal/Comparison/TerminalCompletionNormHeight.lean",
          base/"Terminal/Comparison/TerminalCompletionHeightLogarithm.lean"]
ipra = root / "pra/Derivations/Lean/IPRADerivations"
files += [ipra/"Analysis/Polynomials/RootFinding/Characteristic/GaussianCharacteristicDeterminantProduct.lean",
          ipra/"Analysis/RationalArithmetic/OrderBounds/SlackRemoval/GaussianRationalSlackRemoval.lean",
          ipra/"Analysis/Polynomials/CompanionMatrices/RationalMonicArchimedeanBound.lean",
          ipra/"Analysis/Polynomials/CompanionMatrices/RationalMonicHeightFromRootProducts.lean",
          ipra/"Analysis/Polynomials/CompanionMatrices/RationalMonicFiniteHeight.lean"]
boundary = re.compile(r"^(?:(?:private |protected |noncomputable )?"
                      r"(?:def|theorem|abbrev|structure|lemma)\b|end\b|namespace\b|section\b|"
                      r"variable\b|open\b|set_option\b|/--|/-!)")
declaration = re.compile(r"^(?P<mod>(?:(?:private|protected|noncomputable) )*)"
                         r"(?P<kind>def|theorem|abbrev|structure|lemma)\s+(?P<name>\S+)")
items = []
file_meta = []
for path in files:
    content = path.read_text()
    lines = content.splitlines()
    rel = str(path.relative_to(root))
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    file_meta.append({"path": rel, "sha256": digest, "line_count": len(lines)})
    for index, line in enumerate(lines):
        match = declaration.match(line)
        if not match:
            continue
        end = index+1
        while end < len(lines) and not boundary.match(lines[end]):
            end += 1
        while end>index and not lines[end-1].strip():
            end -= 1
        items.append({"path": rel, "name": match.group("name"),
                      "kind": match.group("kind"), "modifiers": match.group("mod").strip(),
                      "start_line": index+1, "end_line": end,
                      "source": "\n".join(lines[index:end])})
commit = subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"], text=True).strip()
result = {"repository": "https://github.com/VladimirReshetnikov/RH", "commit": commit,
          "scope": "Lexical source declaration inventory; not elaborated dependency graph",
          "files": file_meta, "declarations": items}
args.output.write_text(json.dumps(result, indent=2, ensure_ascii=False)+"\n")
print(f"{len(files)} files; {len(items)} exact source declarations; {args.output}")
