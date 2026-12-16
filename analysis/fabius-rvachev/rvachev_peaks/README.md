# Fourier peaks of the Rvachev up-function

This is a self-contained continuation of Vladimir Reshetnikov's 3 September 2026 rewrite, *Fourier Decay of Rvachev's Up-Function*. The exact source blob and an active link appear in reference 1. References 16–18 identify the three accompanying Fabius manuscripts. The ZIP contains this follow-up and its own computational material.

## Reading

- Theorem 1.1 gives the annular formula for fixed positive moments and maxima.
- Lemma 3.1 and Theorem 3.2 treat the extremal sine product.
- Theorems 5.1, 6.1 and 6.3 give the secondary saddle, the minimum and its displacement.
- Theorem 7.1 and Corollary 8.2 give the sampling law and the exceptional run length.
- Theorem 9.1 identifies subsequential laws for the differences of centered moments.
- Theorem 10.1 treats peak-to-area ratios. Section 11 describes verification.

The claims are mathematical arguments in a research manuscript. They have no machine-checked formalization here. The certificate checks just the two intervals in Section 11.1. The floating-point examples are separate from the proofs.

## Build the paper

The PDF was built with Tectonic 0.17.0. The TeX source has embedded vector plots and bibliography. From this directory run

    tectonic -X compile rvachev_peaks.tex

With a conventional full TeX Live installation one can also use

    latexmk -pdf -interaction=nonstopmode -halt-on-error rvachev_peaks.tex

No code runs during typesetting.

## Checks with Python 3.10 or later

Run these commands with assertions enabled. Only the standard library is needed for the first two.

    python3 certify.py
    python3 verify_words.py

The outputs are recorded in certificate.txt and words.txt. The first program uses rational bounds, integer square roots and alternating Taylor series. The second checks finite polynomial correlations, run identities and centers. The last two checks there use floating-point arithmetic.

For the exploratory calculations, install NumPy and SciPy. The included versions record the tested environment with Python 3.12.16.

    python3 -m pip install -r requirements.txt
    python3 experiment.py > experiment.txt
    python3 displacement.py > displacement.csv

The first command after installation also generates phase.csv, with two log window profiles over a period. The displacement program imports experiment.py and checks the small shift after pairing reflected branches. The highest plotted quadrature depth and numerical truncations do not certify limiting assertions. Small changes between floating-point implementations are expected.

To refresh the inline TikZ paths for both plots, run the following in a working copy of this directory after producing phase.csv.

    python3 curves.py

This last program edits rvachev_peaks.tex in place between the marked figure comments. It is unnecessary for a normal build.
