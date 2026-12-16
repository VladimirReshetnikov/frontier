# Zero-free gaps just above resonance

The note proves the local sharp gap for every fixed K, with K+1 positive
frequencies in progression. It gives the fractional-power exponent,
two explicit terms, and the unique 2K+2-atom positive annihilator.
The proof does not rely on computation.

- resonance_law.tex and resonance_law.pdf: full proof and sources.
- check_constants.py: exact rational checks of Fourier, Chebyshev, and
  expansion identities at K=1 through 40. Uses standard Python 3 only.
- numeric_examples.py: optional high-precision contact continuation
  examples for K=1 through 4. Requires mpmath.
- checks.txt: outputs of the two scripts.

Compile the note with pdflatex twice. The local cutoff depends on K and
is qualitative. Nothing in the argument assumes RH or GRH.
