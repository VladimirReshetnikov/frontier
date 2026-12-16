# The Fabius function at zero

The paper is self-contained. Its first page and Section 2 give the bounded-coefficient expansion for F(2^-n) using (n+k)!, with k=floor(log2 n). Equation (2.5) gives an explicit bound valid at every order. Section 4 gives alternative factorials, and Sections 5–9 treat large orders, truncation, phase dependence and inversion. Section 10.4 proves the bounds in the exact rational certificate.

## Build the paper

Use a recent TeX installation with AMS packages, mathpazo, TikZ, hyperref, titlesec, booktabs, fancyhdr and microtype. The source includes the figure and bibliography. The supplied PDF was built with Tectonic.

    tectonic fabius_asymptotics.tex

Alternatively, run latexmk with its PDF option in a full TeX Live installation.

## Run the exact certificate

Python 3.10 or later suffices for this command. It uses only integer and rational arithmetic from the standard library.

    python certificate.py

Compare the output with certificate.txt and equation (10.1). The common 58 digits concern the factorial-scaled value. None of the numerical tables is needed to prove this enclosure.

## Use the evaluator

The remaining programs use Python 3.10 or later and mpmath 1.3.0. Keep the Python files together. To evaluate F(2^-v), pass v as the first argument. J counts all retained terms including the leading term.

    python -m pip install -r requirements.txt
    python evaluate.py 128 -J 7
    python evaluate.py 512.75 -J 10
    python evaluate.py 1000000 -J 16 --digits 80

The numerical bounds returned by evaluate.py cover analytic truncation only. The product evaluation and the bound itself are performed in floating point. Increase precision to check stability. For a requested precision, truncation can dominate arithmetic error. A relative bound of +inf means that the absolute error estimate did not certify a positive denominator.

## Reproduce the experiments

    python sanity.py
    python integer.py
    python dyadic.py --full
    python verify.py --full

- sanity.py checks the exact finite sum and independent product values against the certificate.
- integer.py evaluates the first seven terms with a local power series and finite differences. Its transcript is integer-results.txt.
- dyadic.py uses periodic Fourier derivatives and polynomial recurrence for all three dyadic expansions. Its transcript is dyadic-results.txt. The field tau is log2(p) minus the chosen integer shift in that run.
- verify.py uses saddle inversion in logarithmic coordinates and checks the mass and log corrections. Its transcript is verification.txt.
- Omitting --full runs shorter checks for the latter two programs. All checks run locally once dependencies are installed.

The results are mathematical research claims with analytic proofs. No Lean build or independent peer review is implied. The fixed-phase sharp lower bound has a different quantifier from the uniform upper estimate along all dyadics.
