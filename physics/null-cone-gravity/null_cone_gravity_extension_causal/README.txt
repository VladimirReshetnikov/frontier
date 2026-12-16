MATTER, CAUSAL CONTINUATION AND INFORMATION IN NULL-CONE QUANTUM GRAVITY

Open null_cone_extension.pdf for the complete report. Table 1 maps all eleven
supplied analyses to their questions and to the answers given in the report.

Rebuild the report
------------------
From this directory, run

  latexmk -pdf -interaction=nonstopmode -halt-on-error null_cone_extension.tex

Alternatively run pdflatex three times. Standard TeX Live with Latin Modern,
amsmath, amssymb, booktabs, tabularx, array, graphicx, geometry, xcolor,
hyperref and fancyhdr is sufficient. The complete TeX sources and vector
figures are included. No bibliography download or network access is needed.

Reproduce the calculations
--------------------------
  python check_atlas.py
  python check_core.py
  python check_radiation.py
  python check_history.py

The first two scripts use only Python 3's standard library. The radiation
checks use NumPy. The history checks use NumPy 2+, SciPy and Matplotlib;
the script also regenerates escape.pdf and conformal.pdf. Computations use
dimensionless units with G = c = hbar = k_B = 1. Section-specific choices
of core radius, regulator, readout and matter content are specified in the
report. verification.txt records the check outputs of this build. The
numerical examples test formulas; the general claims are proved in the text.

Sources
-------
The user-supplied gravity-6.zip contains Chandrasekaran's arXiv:2611.34924v1
and eleven analysis reports. Their directory names are given in Table 1.
The archive and the supplied primary PDF have these SHA-256 digests:

  gravity-6.zip
  f9a532734514b905e5b8269c630f40fb6a190b1ba4c98c749c354264916ead81

  primary PDF inside gravity-6.zip
  d17caccbee57cfbee6fc2eeed2e5a53467c9401be979fd2952aa2bf92d5443af

The report develops conditional effective models and a finite recovery
theorem. It does not assert a nonperturbative derivation of those models
from the source quantization.
