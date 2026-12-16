# The sharp enclosing tetrahedron bound for bodies with a parallelogram projection

The paper proves the factor 9/2 for every compact three-dimensional convex body with a parallelogram as a rank-two affine image. In this class equality holds precisely for parallelepipeds. Every prism over a planar convex body belongs to the class.

The proof includes a finite integer calculation. The unrestricted sharp upper bound remains open in this paper. The reported upper endpoint 6.19 comes from the supplied stability manuscript. The main theorem here is independent of the earlier large subdivisions. Only the compactness corollary in Section 12 invokes the local theorem of the supplied stability manuscript.

## Reading the argument

- Sections 2 and 3 give the enclosure for two fixed planes and state the sharp inequality for a concave function on a square.
- Sections 4 and 5 give the decomposition into tetrahedra. A concave central quadrilateral requires a diagonal comparison.
- Sections 6 and 7 reduce the algebraic inequality to 24 polynomial checks on cubes of dimension six.
- Sections 8 and 9 classify equality, first for the integral and then for the body.
- Sections 10 through 12 give estimates for other projections and explain the remaining problem.
- Section 13 describes verification.

## Rebuilding the paper

All diagrams and references are embedded in the LaTeX file. From this directory, run the following with a full TeX Live installation.

    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_projections.tex
    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_projections.tex

## Checking the proof calculation

The primary verifier uses Python 3.9 or later and only the standard library. It recomputes the coefficients from the formulas and takes no input.

    python3 verify.py

The expected output is in verification.txt. The calculation checks all 1,306,368 tensor Bernstein coefficients using exact integers. The minimum after dividing by the recorded scale is 1/4.

The second program uses SymPy and NumPy. The reference run used SymPy 1.14.0 and NumPy 2.3.5.

    python3 crosscheck.py

It begins with determinants of triangles. It checks the coordinate identity, then uses a different grid and exact interpolation matrices. See crosscheck.txt for the reference output. Both programs should print PASS, with the same 24 minimum values. Neither program requires the supplied archives. The finite verification is not a formalization of the entire proof.

To check the distributed files before rebuilding anything, run the following from this directory.

    sha256sum -c SHA256SUMS
