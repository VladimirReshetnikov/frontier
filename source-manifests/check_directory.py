"""Check the survey directory against the library's package indexes.

Run after staging new papers. Requires Python 3.9+ and Git. It reads the
working copies of the tables and TeX, checking path spelling against Git.
"""
from collections import Counter
import csv
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def packages():
    for table in ("archives.tsv", "source-manifests/bundle-papers.tsv", "source-manifests/native-papers.tsv"):
        with (ROOT / table).open(encoding="utf-8-sig", newline="") as source:
            for item in csv.DictReader(source, delimiter="\t"):
                package = item["directory"]
                if not package.startswith(("complexity-theory/", "geometry/tetrahedra/")):
                    yield package


def check(tex, expected, tracked):
    """Read the directory macros. A topic heading can repeat after a page break."""
    found = Counter()
    errors = []
    topics = set()
    subject = topic = None
    totals = Counter(s.split("/", 1)[0] for s in expected)
    subjects = {}
    for number, line in enumerate(tex.splitlines(), 1):
        match = re.match(r"\\href\{([^/]+)/REVIEW\.md\}\{[^}]*\} & (\d+) & \\hyperlink\{list(\d+)\}", line)
        if match:
            name, count, code = match.groups()
            subjects[code] = name
            if int(count) != totals[name]:
                errors.append(f"Line {number} gives {count} packages for {name}, expected {totals[name]}")
        if line.startswith(r"\subjectindex{"):
            code, _, count = line.removeprefix(r"\subjectindex{").removesuffix("}").split("}{")
            subject = subjects.get(code)
            topic = None
            if not subject or count != f"{totals[subject]} packages":
                errors.append(f"Line {number} has an unknown subject or outdated package count")
        if line.startswith(r"\idxhead{"):
            topic = line.removeprefix(r"\idxhead{").split("}", 1)[0]
            topics.add(topic)
            if topic not in tracked:
                errors.append(f"Line {number} refers to missing topic guide {topic}")
        if not line.startswith(r"\idxrow{"):
            continue
        # Read from the end since titles can contain braced LaTeX expressions.
        fields = line.rstrip("}").rsplit("}{", 3)
        if len(fields) != 4 or not line.endswith("}"):
            errors.append(f"Malformed directory row at line {number}")
            continue
        _, guide, pdf, source = fields
        folder = PurePosixPath(guide).parent
        found[str(folder)] += 1
        if not folder.parts or folder.parts[0] != subject or str(folder.parent / "README.md") != topic:
            errors.append(f"Line {number} puts {guide} under the wrong subject or topic")
        for path, suffix in ((guide, "/README.md"), (pdf, ".pdf"), (source, ".tex")):
            if path not in tracked or not path.endswith(suffix) or folder not in PurePosixPath(path).parents:
                errors.append(f"Line {number} has a missing or misplaced file {path}")
    for package in sorted(expected | set(found)):
        if found[package] != int(package in expected):
            errors.append(f"{package} has {found[package]} entries, expected {int(package in expected)}")
    if Counter(subjects.values()) != Counter(totals.keys()):
        errors.append("The subject table does not match the package indexes")
    return errors, len(topics)


def main():
    paths = subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT)
    tracked = set(paths.decode("utf-8").split("\0"))
    expected = set(packages())
    tex = (ROOT / "research-overview.tex").read_text(encoding="utf-8")
    errors, topic_count = check(tex, expected, tracked)
    with (ROOT / "source-manifests/native-papers.tsv").open(encoding="utf-8-sig", newline="") as source:
        seen = set()
        for item in csv.DictReader(source, delimiter="\t"):
            folder = item["directory"]
            if folder in seen:
                errors.append(f"Repeated original study {folder}")
            seen.add(folder)
            if f"{folder}/README.md" not in tracked or not item["title"].strip():
                errors.append(f"Missing guide or title for {folder}")
            for key in ("pdf", "tex"):
                path = item[key]
                if path not in tracked or not path.startswith(folder + "/") or not path.endswith("." + key):
                    errors.append(f"Missing or misplaced {key} for {folder}")
            if folder in expected and ("}{" + item["pdf"] + "}{" + item["tex"] + "}") not in tex:
                errors.append(f"The directory lists different files for {folder}")
    if errors:
        sys.exit("\n".join(errors))
    print(f"Checked {len(expected)} packages in {topic_count} topics against all three indexes.")


if __name__ == "__main__":
    main()
