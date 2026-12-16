# Paired Barycentric Excursions and Averaged Star Enclosures

Research note, 10 December 2026.

**Result:** For every convex body K in R³, the smallest enclosing tetrahedron has volume strictly less than (27000/3281)|K|. Thus the universal ratio lies in [9/2, 27000/3281], with upper endpoint 8.229198415117… . This is a reduction of 0.241389820177… from the strongest supplied endpoint 144/17 and a 6.079447% reduction of the interval width above 9/2.

## Contents

- `paired_excursions.tex` and `paired_excursions.pdf`: self-contained 11-page research paper (using standard mixed-volume identities).
- `verify.py`: exact rational checks of the continuous normal-skeleton minorant and final contradiction. Python standard library only.
- `verification.txt`: actual verifier output.
- `PROOF_AUDIT.md`: proof chain and scope.
- `SHA256SUMS.txt`: file hashes.

## Reproduction

```
python3 verify.py
pdflatex -interaction=nonstopmode -halt-on-error paired_excursions.tex
pdflatex -interaction=nonstopmode -halt-on-error paired_excursions.tex
```

The verifier uses `fractions.Fraction` and integer cube-root comparisons. It checks all vertex-order changes rather than a directional sampling grid. Displayed decimal approximations are not used in any proof decision. There is no branch-and-bound tree, solver dependency, or reliance on the older certificate.

The two source reports are `tetrahedral_mixed_area_competitors.zip` and `tetrahedral_normal_skeleton.zip`. Their geometric ideas are synthesized and reproved as needed in the new paper. The earlier upper endpoints are reported as stated in those notes; the new proof does not require their verification. No claim to resolve the conjectured optimum 9/2 or to establish priority beyond the supplied reports is made.
