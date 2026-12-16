GAPS AND RESIDUES IN ORDINAL ARITHMETIC
The full spectrum of permuted sums and the multiplicities
of parenthesized powers

Research manuscript, 12 December 2026

Start with ordinal_spectra.pdf. The two parts are independent.
Theorem A classifies all support sizes of permuted sums for n >= 125.
Theorem B concerns the future multiplicities of a uniform value
of prescribed shortest length. Section 11 returns to uniform values
at a specified input length. Section 12 documents the finite checks.

BUILD

The file ordinal_spectra.tex contains all figures and references.
With a recent TeX Live installation including the usual LaTeX extra
packages, Latin Modern and TikZ, run the following command three times.

    pdflatex -interaction=nonstopmode -halt-on-error ordinal_spectra.tex

No external graphics, bibliography processor or shell escape are needed.

REPRODUCE

Run the following commands using Python 3.10 or later. The programs
use only the standard library. Leave assertions enabled.

    python3 spectrum.py
    python3 eleven.py
    python3 powers.py

Each script has a corresponding .txt file containing reference output.
spectrum.py performs the small exhaustive digit calculation used in
the proof and checks the finite tables. The other computations test
instances of the proofs. They are not proofs of asymptotic statements.

GENERATE AN EXAMPLE

    python3 spectrum.py 125 1000000

The two integer arguments are the number n of summands and the desired
support size k. The program accepts n >= 125. It rejects unattainable
targets and otherwise prints a JSON array of n rows. A row [a,b,c]
denotes omega^2 a + omega b + c. Longer rows use descending consecutive
powers of omega in the same way. All rows have equal length. The last
column is the constant coefficient. If k >= n, the list is pairwise
noncommuting. The program checks the constructed support using a separate
recursion on the sets of possible lower tails. Very large n can require
substantial memory, output size and recursion depth.

For a target just below the upper endpoint, one can also import the module.

    from spectrum import make, maximum, count
    n = 126
    rows = make(n, maximum(n)-56)
    assert count(rows) == maximum(n)-56

eleven.py verifies the two examples at the end of Part I by direct ordinal
addition, grouping permutations by their final summand. powers.py checks
the coefficient switches, fixed multiplicities, and a two-variable
recurrence through 400 vertices. Its reported decimals use exact integer
numerators and denominators, rounded for display.

SCOPE

The threshold 125 is sufficient. No claim of optimality is made.
The status of historical priority is discussed in Section 1.3. The
manuscript has not been independently peer reviewed or formally verified.
