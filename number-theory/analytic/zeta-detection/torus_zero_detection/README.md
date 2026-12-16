# Detecting Dedekind zeta zeros in torus fixed fields

Open **torus_zeros.pdf** for the 14-page research note. The complete LaTeX source is **torus_zeros.tex**, including the bibliography. Theorem 3.1 gives the split-torus zero-detection identity in characteristic three. Theorem 5.1 answers the odd-characteristic question about the least possible largest degree in a spectrally detecting family. The table in Section 1 summarizes the sharp abstract multiplicity thresholds for the nonsplit torus.

The proofs apply to finite Galois extensions of number fields and use classical Artin formalism, Hecke holomorphy, and finite-group character theory. The note uses the nonabelian transfers section of ProveIt at revision `60c7bcfc11b70520547b2558295214af542beb18`. Its results are independent of the repository's Riemann-hypothesis argument. The paper distinguishes a formal character witnessing a limitation of the method from an actual zeta zero.

[Source question in the pinned revision](https://github.com/VladimirReshetnikov/ProveIt/blob/60c7bcfc11b70520547b2558295214af542beb18/Analysis/GeneralizedRiemannHypothesis/Article/sections/grp.tex#L2812-L2820)

## Rebuild

With a standard TeX Live installation including Latin Modern and the AMS packages, run twice in the extracted directory.

```sh
pdflatex -halt-on-error torus_zeros.tex
pdflatex -halt-on-error torus_zeros.tex
```

## Reproduce the finite calculations

All five scripts use Python 3 and its standard library. They use exact arithmetic. Run them with assertions enabled. The output of the included versions is recorded in **verification.txt**.

```sh
python3 check_characteristic_three.py
python3 check_four.py
python3 check_matrices.py
python3 check_psl2.py
python3 check_sharp_three.py
```

| Program | What it checks |
| --- | --- |
| check_characteristic_three.py | Class-by-class comparison of both sides of the positive induction identity at q = 9, 27, 81. |
| check_four.py | Degree-four constructions at all 176 qualifying prime powers between 11 and 1000, plus the nonsplit example at 7. |
| check_matrices.py | An independent enumeration of 360 projective matrices at q = 9, checking the split-torus identity and two multiplicity identities. |
| check_psl2.py | Small-group cases in the family optimization and all three exceptional permutation identities. In the output U5 denotes the subgroup U extended by a cyclic group of order five. |
| check_sharp_three.py | Restriction calculations for the characteristic-three witnesses for exponents 2 through 12. |

The manuscript supplies the proofs for the infinite families. The finite calculations check examples and exceptional cases. Publication priority and independent peer review are outstanding.
