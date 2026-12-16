# Algebraic relations among Dedekind zeta values

*Two special values detect arithmetic equivalence*  
Research manuscript, 12 December 2026

## Where to start

- Theorem 1.1 gives the two-value test and its full ideal of relations.
- Sections 2 and 4–6 treat leading Laurent coefficients at all integer arguments. The joint independence conclusions depend on the period and realization results grouped as (P) in Section 1.2.
- Section 3 is a shorter independent route. Theorem 3.3 needs only the logarithm independence statement (L) as its recent input. It uses residues after one common imaginary quadratic base change.
- Section 7 gives an unconditional polynomial-time algorithm for the finite character data. Section 8 gives an unconditional construction of equal-label relations. Completeness for arbitrary values uses (P).
- Section 9 treats Hurwitz zeta values. The approximation exponent in Section 10 also uses the subspace theorem (S).
- Section 11 discusses the examples and implementation. Section 12 lists limitations and further questions.

The proofs are mathematical arguments. The recent source manuscripts and the Lean declarations cited in the paper have not been independently verified for this project. The tests check the finite invariants only.

## Rebuild the paper

The file `zeta_relations.tex` is self-contained, including its bibliography. With a full TeX Live installation including the Palatino, Helvetica and Latin Modern fonts, run the following commands in the extracted directory.

```sh
pdflatex -halt-on-error zeta_relations.tex
pdflatex -halt-on-error zeta_relations.tex
pdflatex -halt-on-error zeta_relations.tex
```

## Reproduce the computations

The code uses Python 3.10 or newer and SymPy. The included results were produced with Python 3.12, SymPy 1.14.0 and mpmath 1.3.0. In a fresh virtual environment, run

```sh
python -m pip install sympy==1.14.0 mpmath==1.3.0
python zeta_rank.py example.json
python zeta_rank.py example.json --residues
python test_rank.py
```

The expected results in the same order are `example-output.json`, `residues-output.json` and `checks.txt`. The test program raises an exception on a failed check. In the supplied example, the two imaginary quadratic zeta values at 3 have a common character label. Multiplying each by the value at 2 separates the labels.

## Input and output

The JSON object `fields` assigns a name to each dense, monic, irreducible integer polynomial. Use descending coefficient order and retain all zeros. The polynomial `[1,0]` represents the rational field. In `products`, each object represents a monomial. Each entry of `terms` is a triple of field name, integer argument and signed integer exponent. The optional `pi` is a signed integer exponent of pi. At a pole or zero, use the leading nonzero Laurent coefficient in powers of the local variable as defined in Section 2.

With `--residues`, the program ignores `products`, chooses the first odd prime avoiding all input discriminants and adjoins the square root of its negative to every field. It then computes the labels of the residues at 1 in field order. The output includes the chosen radicand and defining polynomials of the composita.

In the output, `Qbar` denotes the algebraic numbers and `Qbar_pi` the field obtained by adjoining pi to them. The `trdeg` and `linear_rank` keys give the corresponding entries in Corollary 2.2, subject to the hypotheses above. The `Q_basis_indices` are zero-based. The `gram` matrix includes the pi exponents. The three `degrees_P_T_C` for a field refer to the field itself, its maximal totally real subfield and its largest totally real or CM subfield.

The small-instance program uses numerical proposals for root disks and integer checks to certify separations and factor assignments. It stops if the proposals or precision budget fail. The complexity theorem in Section 7 uses polynomial-time certified root isolation and rational polynomial factorization. The program does not evaluate zeta functions, infer transcendence from decimal expansions or compute the scalar factors of Section 8.

## Integrity

Before rebuilding, run `sha256sum -c SHA256SUMS` in the extracted directory on systems with GNU coreutils. A fresh PDF may differ in timestamps and embedded identifiers.
