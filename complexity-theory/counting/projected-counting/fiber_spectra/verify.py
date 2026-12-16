"""Run every independent finite verification suite (Python standard library)."""

import arithmetic_checks
import cnf_checks
import distribution_checks
import moment_checks


def main():
    for name, suite in (
        ("Exact moment reconstruction", moment_checks),
        ("CNF replica compilation and projection", cnf_checks),
        ("Joint distributions and maximal coupling", distribution_checks),
        ("Arithmetic examples and structural invariants", arithmetic_checks),
    ):
        print(f"\n{name}\n{'=' * len(name)}")
        suite.run()
    print("\nALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
