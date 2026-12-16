# Validation record

Completed 28 November 2026.

## Mathematical scope

The upper and lower proofs were checked separately. The checks covered the
Gamma shape k versus derivative order k-1, continuation-domain geometry,
normalization after truncation, weighted polynomial tails, the entire
extension of the plateau polynomial, the two directions of packet
interference, Schwartz convergence, simultaneous norm normalization, and
all universal-schedule quantifiers.

The absolute-value statement for continuous scalar functions follows from
the intermediate value theorem applied to the positive mean. A common
vector mean does not imply a single simultaneous small point for all
coordinates.

These are ordinary mathematical arguments. No new Lean formalization,
Lean build, or kernel replay was performed.

## Executed finite checks

Command:

    python3 code/verify.py --numeric --output notes/check_results.json

The exact checks passed for all 64 polynomial degrees tested, including
2,080 exact flat-jet identities, frequency support, coefficient norm bounds,
and the rational constants in the gluing estimates. Numerical diagnostics
passed at 90 decimal digits, including a Gamma moment comparison and
999 Chernoff inequality sample points.

The output is retained verbatim in notes/check_results.json. Numerical
checks are diagnostics rather than interval certificates. The finite
script does not prove the infinite construction; that proof is in the paper.

## Document verification

The final LaTeX compilation produced a 17-page PDF. It reported no
unresolved references, overfull boxes, underfull boxes, or compilation
warnings. All pages were rendered with Poppler and visually inspected;
the theorem, gluing, arithmetic, and provenance pages were also inspected
at full render resolution. All PDF fonts are embedded. The figures use
embedded TrueType fonts and vector drawing elements.

The figures were regenerated from code/make_figures.py. The packet
illustration uses high-precision polynomial evaluation and 512 terms of
the sinc product; figures/figure_notes.txt states the truncation bound.
The displayed curve is one normalized packet, not a numerical
approximation to the infinite counterexample.

## Reproduction environment

Python: 3.12.14

- numpy: 2.3.5
- matplotlib: 3.10.8
- mpmath: 1.3.0

The exact algebra checks require only the Python standard library.
Optional numerical checks and figure generation use the listed versions,
which are also recorded in code/requirements.txt.
