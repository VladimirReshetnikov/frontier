CONIC RIGIDITY FOR PERIODIC CAYLEY WALKS

Read conic_walks.pdf for the theorem statements, proofs, comparison with
earlier work, references and remaining questions. The results concern
finite abelian groups and are unconditional.

Rebuild the paper in this directory with a standard LaTeX installation:

    latexmk -pdf conic_walks.tex

Alternatively run pdflatex conic_walks.tex twice. Keep products.tex
beside the main source. It contains the higher-dimensional arguments.

Run the exact checks with Python 3.9 or later, using its standard library:

    python3 check_conic.py
    python3 check_groups.py
    python3 check_products.py

The three matching .txt files record the expected output. check_conic.py
checks the finite-plane spectrum, the half-period kernel and the full orbit
of the smallest ternary examples. check_groups.py exhausts the two other
abelian hosts of order 27 and checks examples for primes 7 and 11.
check_products.py compares two computations of every eigenvalue for
the glued examples in dimension five and the product in dimension six.

Repository question and unrestricted equality cases:
https://github.com/VladimirReshetnikov/ProveIt/blob/068faff42113a228ce24c04733308f6854e43511/Analysis/GeneralizedRiemannHypothesis/Article/sections/grw.tex#L2556-L2562
https://github.com/VladimirReshetnikov/ProveIt/blob/068faff42113a228ce24c04733308f6854e43511/Analysis/GeneralizedRiemannHypothesis/Article/sections/grw.tex#L606-L633
