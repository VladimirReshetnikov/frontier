# Lorentz degree of the scaled Chebyshev family

- scaled-chebyshev-lorentz.tex and .pdf: proof, exact eventual integer degree, and limiting constant.
- certify-endpoint.js: outward-rounded rational proof of the fixed-index bounds. Run with Node; no dependencies.
- check-finite.js: independent exact coefficient checks for every even degree from 2 through 64. A floating approximation proposes a degree, but exact integer coefficients are checked at that degree and at the previous one.
- checks.txt: recorded checker output.

The proof resolves the scaled-family limit subquestion of ProveIt's Question 4, not the thin-ellipse minimum-degree profile.
