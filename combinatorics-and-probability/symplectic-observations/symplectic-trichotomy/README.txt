THREE DETECTION LAWS FOR FINITE-FIELD CYCLE OBSERVATIONS
29 November 2026

symplectic_trichotomy.tex contains the complete paper.
symplectic_trichotomy.pdf is its compiled rendering when included.
verify_trichotomy.py supplies exact finite checks and reproducible numerical
diagnostics. verification.json records the executed results.

MAIN RESULT
For independent nonzero vectors in F_q^2 observed by alternating pairings
along a cactus graph, compare the edge labels with independent labels having
the exact same one-edge marginal. For m cycles of fixed length ell and q
tending to infinity, the sharp total-variation windows are:

odd ell:    m / q^(ell-1) -> tau; limit 1 - exp(-ell*tau)
ell = 4:    m / q -> tau; limit TV(Poisson(tau), Poisson(2*tau))
even ell>=6: m / q^(ell-3) -> tau; limit 2*Phi(sqrt(tau)/2) - 1

Every fixed ambient symplectic dimension >=4 instead has a Gaussian window
at the scales stated in Theorem 1.2. Theorem 6.1 gives the complete mixed
profile for any fixed finite collection of cycle lengths.

For odd ell, m=floor(q^(ell-3/2)) gives total variation tending to zero while
chi-square divergence is exp((1+o(1))*sqrt(q))-1. Thus the raw second moment
can give a completely misleading apparent detection scale.

STATUS
Complete human-readable proof, unconditional; no RH/GRH input. No Lean
formalization is claimed. Exact finite formulas are inherited from ProveIt
and rederived. Proposed new results are their growing-field asymptotics,
the dimension-two trichotomy, and the mixed experiment. Targeted comparison
found no duplicate in the current source or four nearby incoming archives;
global priority and major-breakthrough significance are not established.

PROVENANCE
VladimirReshetnikov/ProveIt, commit
ef7dd0cf7be1ded73d26ec52e8b00e030a50c792,
Analysis/GeneralizedRiemannHypothesis/Article/sections/cmp.tex,
source labels spn:thm:cycle-fourier, spn:thm:cycle-law,
spn:thm:cycle-distances, spn:thm:cactus, spn:thm:cactus-detection.

REPRODUCTION
pdflatex -interaction=nonstopmode -halt-on-error symplectic_trichotomy.tex
pdflatex -interaction=nonstopmode -halt-on-error symplectic_trichotomy.tex
python3 verify_trichotomy.py

Exact checks need only Python's standard library:
python3 verify_trichotomy.py --exact-only
The optional numerical diagnostics require NumPy. They are not proofs.
