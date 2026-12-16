"""Verify split research bundles or copy one into its original relative layout."""

import argparse
import csv
import hashlib
from pathlib import Path
import re
import stat
import unicodedata


ROOT = Path(__file__).absolute().parent.parent
MANIFEST = ROOT / "source-manifests" / "bundle-files.tsv"
HEADER = ["bundle", "original_member", "filed_path", "sha256"]
DEVICE = re.compile(r"(?:con|prn|aux|nul|conin\$|conout\$|(?:com|lpt)[0-9¹²³])", re.I)


def parts(name):
    """Require portable, slash-separated relative paths."""
    items = name.split("/")
    for item in items:
        if (not item or item.endswith((" ", ".")) or item.casefold() == ".git"
                or DEVICE.fullmatch(item.split(".")[0].rstrip())
                or re.search(r'[\x00-\x1f\x7f\\:*?"<>|]', item)):
            raise ValueError(f"unsafe path {name!r}")
    return items


def check_path(path, directory=False):
    """Reject links and Windows reparse points throughout the path."""
    for p in (*reversed(path.parents), path):
        meta = p.lstat()
        if (stat.S_ISLNK(meta.st_mode) or getattr(meta, "st_file_attributes", 0)
                & stat.FILE_ATTRIBUTE_REPARSE_POINT):
            raise ValueError(f"link or reparse point at {p}")
        expected = stat.S_ISDIR if directory or p != path else stat.S_ISREG
        if not expected(meta.st_mode):
            raise ValueError(f"unexpected file type at {p}")
    return meta


def load():
    check_path(MANIFEST)
    bundles, seen = {}, {}
    with MANIFEST.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", strict=True)
        if next(rows, None) != HEADER:
            raise ValueError("unexpected bundle manifest header")
        for name, member, filed, digest in rows:
            if len(parts(name)) != 1 or not re.fullmatch(r"[0-9a-fA-F]{64}", digest):
                raise ValueError(f"invalid bundle name or digest on line {rows.line_num}")
            # Include directories to catch file/directory conflicts in either order.
            path = [name, *parts(member)]
            key = tuple(unicodedata.normalize("NFC", p).casefold() for p in path)
            for i in range(1, len(path)):
                if seen.setdefault(key[:i], path[:i]) != path[:i]:
                    raise ValueError(f"path collision in {name!r} at {member!r}")
            if key in seen:
                raise ValueError(f"duplicate or conflicting path {name!r}/{member!r}")
            seen[key] = None
            bundles.setdefault(name, []).append((Path(*path[1:]), ROOT.joinpath(*parts(filed)), digest.lower()))
    if not bundles:
        raise ValueError("empty bundle manifest")
    return bundles


def run(args):
    bundles = load()
    if args.bundle is not None:
        if args.bundle not in bundles:
            raise ValueError(f"unknown bundle {args.bundle!r}")
        bundles = {args.bundle: bundles[args.bundle]}
    payload = []
    count = 0
    for entries in bundles.values():
        for member, source, digest in entries:
            mode = check_path(source).st_mode
            data = source.read_bytes()
            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError(f"SHA-256 mismatch for {source}")
            count += 1
            if not args.check:
                payload.append((member, data, mode))
    if args.check:
        print(f"Verified {count} files in {len(bundles)} bundles.")
        return
    target = args.target.absolute()
    check_path(target.parent, directory=True)
    target.mkdir()
    for member, data, mode in payload:
        dest = target / member
        dest.parent.mkdir(parents=True, exist_ok=True)
        check_path(dest.parent, directory=True)
        with dest.open("xb") as stream:
            stream.write(data)
        if mode & 0o111:
            dest.chmod(dest.stat().st_mode | (mode & 0o111))
    print(f"Reassembled {count} files in {target}.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("bundle", nargs="?", help="exact bundle basename from bundle-files.tsv")
    cli.add_argument("target", nargs="?", type=Path, help="new directory under an existing parent")
    cli.add_argument("--check", action="store_true", help="verify one bundle or all bundles without writing")
    args = cli.parse_args()
    if args.check and args.target is not None:
        cli.error("--check takes no target")
    if not args.check and (args.bundle is None or args.target is None):
        cli.error("supply a bundle and a new target directory, or use --check")
    try:
        run(args)
    except (OSError, ValueError, csv.Error) as exc:
        cli.exit(1, f"Error: {exc}\n")
