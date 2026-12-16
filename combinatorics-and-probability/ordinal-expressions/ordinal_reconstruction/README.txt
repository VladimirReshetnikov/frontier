RECONSTRUCTING ORDINAL POWERS FROM MULTIPLICITIES
Research manuscript, 12 December 2026

Start with ordinal_reconstruction.pdf. The source is self-contained.
Theorems A and B concern exact reconstruction and the ordering of the
growth rates. Theorem C gives the minimum spacing. Part III is independent
and proves Theorem D for permuted sums with bounded Cantor exponents.
Section 11.1 gives the numerical correction to the reviewed manuscript.

BUILD

With a current TeX Live installation including Latin Modern, TikZ,
microtype, titlesec, the AMS packages, booktabs, mathtools, enumitem,
fancyhdr and hyperref, run this command three times in this directory.

    pdflatex -interaction=nonstopmode -halt-on-error ordinal_reconstruction.tex

No external graphics, bibliography program, data files or shell escape
are needed for the paper. The PDF has internal references and bookmarks.

REPRODUCE

Run with standard Python 3.10 or later. Keep assertions enabled and all
five Python files in the same directory. Each script's reference output
is supplied in the .txt file with the matching stem.

    python3 powers.py
    python3 spacing.py
    python3 radius.py
    python3 levels.py
    python3 transition.py

powers.py enumerates by the last exponentiation through 15 leaves and
checks the reciprocal polynomials, ambiguity counts, rate comparisons
and traversal decoder. Each pair of parentheses denotes one vertex,
so () denotes a leaf and (()()) denotes a root with two leaf children.
The reported rate gaps through 12 use integer bisection and are printed
as rounded decimal values. The decoded predicate in these tests uses
the actual tree order, independently checked against the rate intervals.

spacing.py evaluates the explicit pair in Theorem C by decimal Newton
iteration at two working precisions. The ratios are numerical checks
of that construction, not interval certificates or exhaustive minima.

radius.py gives a rational certificate for the two endpoints bounding
Otter's radius. levels.py imports the tree counts from radius.py. It
tests the capacity recurrence, comparisons between the OEIS sequences,
mixed signed shifts, relation matrices and simultaneous test arrays.
transition.py imports levels.py, constructs three examples at the
degree-three transition and counts via actual unions of ordinal tails.
The small examples need not satisfy the sufficient threshold in Theorem D.

The previous manuscript's files are not needed to build or run these
checks. Its scripts are distinct from the scripts in this package.
The general theorems are proved in the manuscript. The finite computations
are reproducibility checks. No formal proof assistant or peer review is
claimed.
