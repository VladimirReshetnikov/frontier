The critical rank law for products of random codes at every aspect ratio

Read rank_one.pdf for the complete manuscript. The main LaTeX source is
rank_one.tex. Keep comparison.tex, finite.tex and binary.tex beside it.
With a standard TeX Live installation, build from this directory by running

    pdflatex rank_one.tex
    pdflatex rank_one.tex

To reproduce the binary computations with Python 3.10 or later, run

    python3 check.py --output reproduced.csv

checks.csv is the saved reference output from the default seeded run.
The exhaustive rows enumerate all ordered pairs of generator columns in
the two stated sampling models. In these tests the second factor is uniform
on the entire vector space. The x_law field specifies whether the first
factor is uniform on all vectors or only on nonzero vectors. Full rank in
the CSV means spanning the entire coefficient space. The column of limiting
reference values is distinct from the finite exact probability column.

The source subsection, the published problems, and the version of the
systematic-code preprint used for the comparison are linked in the paper.
