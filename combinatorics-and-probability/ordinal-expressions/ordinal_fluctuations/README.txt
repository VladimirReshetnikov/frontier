FLUCTUATIONS AND EXTREMAL GAPS FOR ORDINAL POWERS
Research manuscript, 12 December 2026

Files and reading order
-----------------------
ordinal_fluctuations.pdf is the paper. Its self-contained source is
ordinal_fluctuations.tex. The diagrams and bibliography are embedded.
The last page gives a notation and proof guide.

For the questions in A golden-ratio cascade for ordinal powers, see
Theorems A and B and Parts I and IV. In particular Theorem 12.1 gives
individual moment coefficients and the sharp tail. Section 13.3 gives
the tail of the information residual. Section 14.2 encloses the two new
constants by integer interval arithmetic.

Part II extends the agreement law of How often do ordinal expressions
agree? The height-one contribution to the unnormalized sum of powers
of representation counts is one for every length above one. Section 8
explains this correction to the earlier proof.

Part III answers the second question in Reconstructing ordinal powers
from multiplicities. The finite search and the eventual theorem do not
identify the least size from which the shape always wins. The program
checking larger sizes compares the two explicit candidate heights.

Build
-----
From this directory with a recent TeX Live installation, run

  pdflatex -interaction=nonstopmode -halt-on-error ordinal_fluctuations.tex
  pdflatex -interaction=nonstopmode -halt-on-error ordinal_fluctuations.tex
  pdflatex -interaction=nonstopmode -halt-on-error ordinal_fluctuations.tex

No external graphics, bibliography processor, or shell escape are needed.

Verification
------------
Use Python 3.10 or later with its standard library. Leave assertions
enabled. In a POSIX shell use

  sh verify.sh > reproduced.txt
  diff -u checks.txt reproduced.txt

Alternatively, run the files below with Python in the order shown.
The last displayed digits of logarithms or formatted real ratios can
depend on the platform. All certificates use exact integer comparisons.

  check.py
    Forms the answer distributions by bracketing at the outermost
    exponentiation. Checks the fiber coefficients, critical weights,
    the leaf-placement formula, and both gap searches through size 13.
    Rounded rate numerators are in units of 2^(-64). The last table is
    descriptive and uses natural logarithms.

  critical.py
    Reproduces the two interval tests for Theta. This adapts certify.py
    from the supplied ordinal_cascade archive and supplies the integer
    interval operations used by tail.py.

  tail.py
    Integrates the parameter derivative and the real boundary problem
    simultaneously. Encloses B_* and C_* with the infinite remainder
    included. The proof of the remainder bound is in the paper.

  heights.py
    Imports check.py. Computes exact path modes by series extraction,
    including an upper bound for every omitted candidate. For the
    two candidate gaps, a decimal calculation proposes root intervals.
    Integer interval arithmetic verifies the signs and the order of
    the resulting gap intervals. The H_* approximations and the final
    scaled ratios are illustrative numerical outputs.

checks.txt records a successful run. The computational examples do not
replace the proofs of the limit laws or the eventual shape theorem.
