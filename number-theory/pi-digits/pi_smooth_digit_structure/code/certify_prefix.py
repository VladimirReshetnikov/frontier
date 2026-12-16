#!/usr/bin/env python3
"""Certify 65,536 binary fractional digits of pi with exact integer intervals.

Run from any directory.  Requires the companion verify.py beside this script
and Python 3.10+; standard library only.  Default outputs are in ../data.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

SCRIPT = Path(__file__).resolve()
from verify import PiInterval  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--length", type=int, default=65536)
    parser.add_argument("--guard-bits", type=int, default=128)
    parser.add_argument("--output-dir", type=Path, default=SCRIPT.parents[1] / "data")
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    start = time.monotonic()
    assert args.length > 0 and args.guard_bits >= 32
    pi = PiInterval(args.length + args.guard_bits)
    scale = 1 << args.length
    scaled_floor = pi.floor_multiple(scale)
    integer = scaled_floor - 3 * scale
    assert 0 <= integer < scale
    digits = format(integer, f"0{args.length}b")
    assert len(digits) == args.length
    args.output_dir.mkdir(parents=True, exist_ok=True)
    output = args.output_dir / f"pi_binary_{args.length}.txt"
    payload = (digits + "\n").encode("ascii")
    output.write_bytes(payload)
    certificate = {
        "method": "Machin identity with outward integer term and alternating remainder bounds",
        "length_binary_fractional_digits": args.length,
        "enclosure": "pi_low_hex / 2^precision_bits <= pi <= pi_high_hex / 2^precision_bits",
        "precision_bits": pi.bits,
        "guard_bits": args.guard_bits,
        "pi_low_hex": format(pi.low, "x"),
        "pi_high_hex": format(pi.high, "x"),
        "width_scaled_units": pi.high - pi.low,
        "arctangent_terms": pi.terms,
        "endpoint_floors_agree": True,
        "scaled_pi_floor_hex": format(scaled_floor, "x"),
        "integer_part": 3,
        "digit_file": output.name,
        "digit_file_bytes": len(payload),
        "digit_file_sha256": hashlib.sha256(payload).hexdigest(),
        "fractional_digits_sha256_without_newline": hashlib.sha256(digits.encode("ascii")).hexdigest(),
        "first_64_digits": digits[:64],
        "last_64_digits": digits[-64:],
        "uses_floating_point_pi": False,
    }
    if args.compare is not None:
        original = args.compare.read_bytes()
        certificate["comparison"] = {
            "reference_filename": args.compare.name,
            "reference_bytes": len(original),
            "reference_sha256": hashlib.sha256(original).hexdigest(),
            "bytes_equal": original == payload,
            "digits_equal_after_removing_whitespace": b"".join(original.split()) == digits.encode("ascii"),
        }
    cert_path = args.output_dir / f"pi_binary_{args.length}_certificate.json"
    cert_path.write_text(json.dumps(certificate, indent=2) + "\n")
    elapsed = time.monotonic() - start
    print(f"Certified {args.length} binary digits in {elapsed:.3f} seconds.")
    print(f"Wrote {output} and {cert_path}.")
    print("SHA256", certificate["digit_file_sha256"])
    print("terms", pi.terms, "; interval width units", pi.high - pi.low)
    if "comparison" in certificate:
        print("Comparison:", json.dumps(certificate["comparison"]))


if __name__ == "__main__":
    main()
