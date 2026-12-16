Euler-factor disagreement densities
Research manuscripts | November 28, 2026

Read nonabelian.pdf for the main theorem on Artin representations.
Read spectrum.pdf for the Dirichlet case, explicit numerical classifications,
and an inverse theorem. Either paper can be read independently.

For two representations of equal degree, compare their entire Frobenius
characteristic polynomials at each unramified prime. The disagreement
density is the natural density of primes at which the polynomials differ.
With the representations varying and the degree n fixed, the attainable
densities, in their usual increasing order, have the following order types.

  Products of n Dirichlet L-functions                omega^n
  Pairs of degree-n finite-image Artin representations  omega^floor(3n/2)

Here omega is the order of the nonnegative integers. If r is the displayed
exponent, the r-th iterated set of accumulation points of the closure
consists exactly of 1. One further iteration is empty. Every point of both
closures is rational. In degree two the Artin answer is already attained
by irreducible projectively dihedral pairs. In higher degrees the sharpness
proof permits direct sums. The Dirichlet manuscript also shows that, as
the degree varies, every rational disagreement in [0,1) actually occurs.

Contents

  nonabelian.pdf / .tex   The exact accumulation order of Artin
                           local-factor densities
  spectrum.pdf / .tex     The order type of prime-disagreement densities
  verify_artin.py         Exact checks on dihedral blocks, scalar twists,
                           and the bound for rational cycle constituents
  verify.py               Exact checks for Dirichlet character examples
                           and the degree-two classification
  checks-artin.txt        Output of verify_artin.py
  checks-dirichlet.txt    Output of verify.py

Reproducing the finite checks

  python3 verify_artin.py
  python3 verify.py

Both scripts use only the Python standard library (Python 3.8 or later).
They enumerate finite models using exact arithmetic. The general proofs
are in the manuscripts. The package includes no Lean formalization.

Rebuilding the papers

  pdflatex nonabelian.tex
  pdflatex nonabelian.tex
  pdflatex spectrum.tex
  pdflatex spectrum.tex

Use a standard TeX Live distribution with Latin Modern, AMS-LaTeX,
mathtools, microtype, geometry, and hyperref.

Origin of the question

ProveIt, Analysis/GeneralizedRiemannHypothesis, section on matching local
Euler factors. The proofs use its finite-group viewpoint and are
independent of RH and GRH. The source snapshot is

https://github.com/VladimirReshetnikov/ProveIt/blob/b9eb1251039c9843e4790f0a1f3b7591a5b294d3/Analysis/GeneralizedRiemannHypothesis/Article/sections/eul.tex

The manuscripts contain bibliographies and identify the scope of the
results. They are research drafts supplied for independent review.
