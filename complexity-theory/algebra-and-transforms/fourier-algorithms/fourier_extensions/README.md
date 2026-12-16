# Fast Fourier transforms beyond solvable groups

[Topic](../README.md) · [Paper](bruhat_fft.pdf) · [LaTeX source](bruhat_fft.tex) · [Overview](../../../complexity-overview.pdf)

Start with the [general finite-group bounds](../finite-group-transforms/README.md). This paper treats groups with bounded or rank-one nonabelian composition factors. The triangular cell contributes data at repeated roots. The construction also covers subquotients of degree-two general linear groups over finite commutative rings.

Compile the standalone source with pdfLaTeX. The [finite checks](check_bruhat.py) use exact arithmetic in auxiliary fields. Run with Python 3.9 or newer and assertions enabled. Passing 4 and 5 as arguments restricts the run to those two field orders. The [fold checks](check_folds.py) cover shifted grids and frequency selection for cyclic transforms.
