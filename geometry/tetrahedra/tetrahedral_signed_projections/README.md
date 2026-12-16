# Signed projections and the volume of enclosing tetrahedra

For a convex body K in three dimensions, write m(K) for the minimum volume of a containing tetrahedron. The paper gives two computer-assisted upper bounds for m(K) divided by the volume of K.

| Class | Bound in the supplied endpoint report | Bound in this paper |
| --- | ---: | ---: |
| Centrally symmetric | 1350/271 | 243/49 |
| General | 75/13 | 45/8 |

The lower bound for both suprema is 9/2. The extremality of the cube remains open in this work.

## Contents

- The 25-page PDF and its self-contained LaTeX source include the geometric reductions, the two certificates, the comparison with the ProveIt theorem catalogs, the bibliography and all diagrams.
- The verification directory contains both complete checkers, a supplementary example script and the reference outputs.
- SHA256SUMS covers every distributed file except itself.

## Rebuild the article

Use TeX Live with Latin Modern, AMS, mathtools, microtype, geometry, fancyhdr, titlesec, booktabs, TikZ and hyperref.

~~~sh
pdflatex -halt-on-error tetrahedral_signed_projections.tex
pdflatex -halt-on-error tetrahedral_signed_projections.tex
pdflatex -halt-on-error tetrahedral_signed_projections.tex
~~~

The paper needs no external graphics, bibliography file or shell escape. Typesetting does not run the proof checks.

## Reproduce the finite proofs

Run from this directory on Linux with Python 3.10 or later and GNU C++17 with OpenMP, signed 128-bit integer support and the sanitizers specified by the shell script. Keep assertions and arithmetic checks enabled. No solver or third-party Python modules are needed.

~~~sh
sha256sum -c SHA256SUMS
cd verification
python3 symcheck.py
sh run.sh 9
python3 examples.py
~~~

The symmetric checker proves the rational lemma in Section 8. It prints PASS after 145 bisections and 146 terminal boxes. The general verifier rebuilds the executable in a temporary directory, runs two full traversals, and should print PASS for each. The thread count may be changed. Progress lines go to standard error. The reference execution used GCC 14.2 on x86-64 Linux with nine threads and took about 75 seconds. Hardware and the choice of floating-point proposals can change timing and tree counts. Every acceptance decision uses rational bounds. The supplied outputs record 54,424 and 2,917,433 terminal boxes, respectively.

The optional examples script checks local identities and examples, including 3,081 planar hulls. Those examples play no role in certifying a universal upper bound.

## Provenance

The main source is the supplied manuscript *Endpoint inequalities for the volume of enclosing tetrahedra* and its verification archive. The present article reuses parts of its normalization, mixed-volume projection argument, symmetric endpoint inequalities, elementary estimates, and exterior verification. The new direct.hpp replaces the earlier local area calculation. The signed displacement lemma, simultaneous tilts for arbitrary bodies, quadratic form and scale elimination are in Sections 5, 9 and 10. The new triangle variance argument and symmetric rational computation are in Sections 7 and 8. The complete checks here run independently of previous result logs. The proofs have not been formalized in a proof assistant.
