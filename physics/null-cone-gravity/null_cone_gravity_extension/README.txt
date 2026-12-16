Matter, interior continuation and information in null-cone quantum gravity
Research note, 27 November 2026

Open null_cone_extension.pdf to read the report. The main source,
null_cone_extension.tex, contains all sections, equations and references.
The figure used by LaTeX is included in checks/core_figure.pdf.

To rebuild the paper in a standard TeX Live installation, run the following
commands from this directory:

    pdflatex -halt-on-error null_cone_extension.tex
    pdflatex -halt-on-error null_cone_extension.tex

The optional Python 3 checks use NumPy, SciPy, SymPy and Matplotlib:

    python checks/geometry_checks.py
    python checks/check_information.py
    python checks/atlas_checks.py
    python checks/check_consistency.py
    python checks/core_figure.py

The last command regenerates the figure and checks the stationary invariant,
trapping condition and null-ray integration. The other scripts check the
Kerr-Newman trigger, isometric emission examples, shell-clock measurement,
causal outlet capacity, spherical reduction and radial null-energy sign.

The primary manuscript and eleven companion reports are identified in the
source guide of the paper. They are the inputs in gravity-6.zip. No copy
of the input archive is needed to compile the new report.
