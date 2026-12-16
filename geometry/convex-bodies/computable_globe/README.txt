A COMPUTABLE GLOBE WITH NO COMPUTABLE SHORTEST ROUTE
Research note prepared for Vladimir Reshetnikov
25 November 2026

CONTENTS
computable_globe.pdf  - Complete typeset research note, including proofs.
computable_globe.tex  - Self-contained LaTeX source with embedded bibliography.
README.txt           - This file.

MATHEMATICAL CONTENT
* Computable smooth centrally symmetric strictly convex near-sphere.
* Exact pole-to-pole distance pi, with every shortest route a unit semicircle.
* Arbitrarily large fractions of successful headings and surface area.
* No computable interior point on any shortest route.
* Computable total surface area, noncomputable optimal-route area.
* A uniform realization of arbitrary effectively closed meridian sets.
* An obstruction for real-analytic radial surfaces with computable derivatives.
* Explicit effective smooth bump tails, a global convexity proof, an ambient
  geodesic ODE, and a compact formula for the computable intrinsic distance.

STATUS
The note provides mathematical proofs and identifies the established
computability ingredients. Historical novelty of the exact combined
geometric theorem has not been verified. No machine-checked formalization,
publication, or external peer review is claimed.

BUILD
Use a complete LaTeX distribution with the standard packages listed at the
start of the source, including Latin Modern fonts. Run:

    pdflatex -interaction=nonstopmode -halt-on-error computable_globe.tex
    pdflatex -interaction=nonstopmode -halt-on-error computable_globe.tex

There are no external figures, bibliography files, or source dependencies.
