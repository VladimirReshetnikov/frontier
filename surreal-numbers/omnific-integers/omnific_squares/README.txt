Sums of squares of omnific integers
===================================

Files
  omnific_squares.tex   LaTeX source (single file; pdfLaTeX, three passes, no shell escape)
  omnific_squares.pdf   Compiled paper (19 pages)
  check_squares.py      Finite checks of the explicit identities (Python 3.10+;
                        standard library, numpy optional for one numeric test)
  check_output.txt      Output of the script

Main results
  A. Rotation principle: the length of x in Oz is the maximum of its length over the
     ring of surreals without infinitesimal terms and the length of its constant term in Z.
  B. With X_i = sum_k k^i omega^(1/k), the map T_i -> X_i from R[T_1..T_n] to Oz preserves
     the least number of squares. Hence the Pythagoras number of Oz is infinite, and
     Motzkin's polynomial at (X_1, X_2) is nonnegative at every real point of Oz but is
     not a sum of squares.
  C. For every ordered abelian group G the Pythagoras number of Z + R((G^{<0})) is 4 or
     infinity; it is 4 exactly when G is a direct sum of copies of Z along a well-ordered
     set of scales.
  D. P(omega^gamma) is a sum of squares in Oz iff P >= 0 on [0, infinity).
  E. The Gaussian ring Oz[i] has Pythagoras number 3.

Status
  Written proofs, not refereed and not formalized. Section 9 of the paper lists the
  external inputs. Theorem D depends on Abramov's polynomiality theorem for
  F((R^{<=0})), which is cited and not reproved; the germ calculus used for B and C is
  proved in Appendix A.

Source material
  https://github.com/VladimirReshetnikov/frontier/tree/main/surreal-numbers
