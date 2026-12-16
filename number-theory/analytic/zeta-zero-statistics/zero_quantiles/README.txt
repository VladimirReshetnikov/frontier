A displaced transition for the mass carried by Riemann zeros
November 28, 2026

Read zero_quantiles.pdf for the theorem statements and complete proofs.
The numbers gamma_j are fixed zero ordinates. The random variables are
the independent masses placed at those ordinates. The limits take the
height to infinity with the quantile and the gamma shape fixed.

Rebuild from this directory using a standard TeX Live installation.
    pdflatex zero_quantiles.tex
    pdflatex zero_quantiles.tex

The two certificate scripts require only Python 3 and no downloaded data.
    python3 checks.py
    python3 quantile_sign.py
Their expected outputs are checks.txt and quantile_sign.txt.
checks.py encloses the median parameters and the cost at the typical
median. quantile_sign.py verifies the signs at two fixed fractions and
a bound for the small-quantile limit. All enclosures use rational
arithmetic with explicit series tails. Run Python with assertions enabled.

displacement.pdf is the figure embedded by the TeX source. To regenerate
it, run python3 plot_displacement.py with NumPy, SciPy and Matplotlib
installed. The plotted curve is illustrative; the proofs and rational
certificates are independent of graphical or floating-point evaluation.

Repository source
https://github.com/VladimirReshetnikov/ProveIt/blob/d82bea5f4ce8299ab971c78277d2fa423b06ed6b/Analysis/GeneralizedRiemannHypothesis/Article/sections/lih.tex
The late-quantile theorem begins at line 2266, its explicit formula at
line 2399, and the two questions answered here are at lines 2928-2930.
