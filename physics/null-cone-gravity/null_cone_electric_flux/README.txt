Electric flux on a finite null region
A spherical Einstein–Maxwell extension of Chandrasekaran's proposal
27 November 2026

Start with electric_flux.pdf. Its TeX source is electric_flux.tex.
Sections 2–4 derive the electric charge, its quantum sewing rule and its
classical gravitational backreaction. Sections 5–7 give the two-path shell
amplitude, inversion of the electric-flux distribution, and a sign-sensitive
readout. Section 8 evaluates the weight on charged-horizon null tiles.
The paper's first section maps all eleven reports in the input archive.

The electromagnetic factor is exact on a prescribed regular spherical
history, for a compact U(1) field with no magnetic flux or theta term.
The gravitational checks are classical. The calculation of shell
interference assumes controlled paths on a common geometry.

Build with a standard TeX Live installation from this directory:
    pdflatex -interaction=nonstopmode -halt-on-error electric_flux.tex
    pdflatex -interaction=nonstopmode -halt-on-error electric_flux.tex

The required vector figure shell_histories.pdf is included. To redraw it:
    python3 shell_histories.py
The optional redraw uses matplotlib and numpy.

Reproduce the numerical checks:
    python3 check_extension.py
This script uses only the Python standard library. checks.txt records its
output. The analytic proofs appear in the paper. The checks exercise
quadrature and null-edge refinement, radial-ray integration at the horizon,
the boundary-Haar projector, norm and kernel composition, shell energy,
relative phase, sign discrimination, revival and Fourier inversion.

Primary input: Venkatesa Chandrasekaran, An algebraic quantization of
gravity from the null cone, arXiv:2611.34924v1, and the eleven accompanying
analysis reports supplied in gravity-6.zip. Literature references are in
the PDF and TeX.
