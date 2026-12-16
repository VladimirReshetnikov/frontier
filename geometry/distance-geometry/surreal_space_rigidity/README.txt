Rigidity of monomial distances in surreal three-space
The link of an edge, far apexes, and a Beckman-Quarles theorem at every scale
Research manuscript for Vladimir Reshetnikov, 12 December 2026
Third paper of the distance-geometry series (after surcomplex_distance_graphs
and surcomplex_rigidity)

Contents

  surreal_space_rigidity.pdf   23-page paper
  surreal_space_rigidity.tex   Complete LaTeX source with diagrams and references
  verify.py                    Exact checks, including the Groebner certificates
                               of Lemma 4.8 (the only machine step of the proof)
  verification.txt             Expected standard output of verify.py
  cube_check.py                Exhaustive check of the case analysis of Section 5
  cube_check.txt               Expected standard output of cube_check.py
  search.py                    Independent numerical search for Lemma 4.8
  search.txt                   Expected standard output of search.py

Main results

  Theorem A   Every edge-preserving map of the monomial distance graph of
              No^3 into itself is  x -> b + lambda U sigma(x),  sigma a field
              embedding of No preserving the monomials.  In particular it is
              injective and reflects adjacency.  This answers, in dimension
              three, question 6 of the second paper and question 3 of the
              first.  Theorem 1.2 is the same statement for arbitrary
              non-archimedean real closed fields with monomial groups.
  Theorem B   Classification of closed chains of four common neighbours of
              an edge: four families (R), (C), (C'), (M).
  Theorem C   One-distance theorem in dimension n >= 3 over real closed
              fields, including maps with a kernel.
  Theorem D   Maps No^n -> No^(2n) preserving the exact length of every
              monomial edge that are not semilinear.

Reading guide

  Pages 2-4 state the theorems and outline the proof.
  Section 2   cliques are simplices; a spindle that needs a triangle.
  Section 3   the link of an edge: four kinds of circles, the angle formulas,
              a reflection and two inversions.
  Section 4   proof of Theorem B.  Statements 4.1-4.7 are proved by hand.
              Lemma 4.8 (chains containing a same-kind step) is
              computer-assisted: Lemma 4.7 continues the closing identity
              from infinitely separated scales to the regular tetrahedron,
              and verify.py certifies that the resulting polynomial systems
              have no other solutions.
  Section 5   a four-dimensional cube of rotations (Proposition 5.1).
  Section 6   seven apexes cannot fit into six positions (Proposition 6.1);
              spheres go to spheres.
  Section 7   proof of Theorem C.
  Section 8   gluing the scales; proof of Theorem A and corollaries.
  Section 9   a lattice counterexample at one scale, and Theorem D.
  Section 10  context, scope of the checks, six open questions.

Build

  Use a current TeX Live or MiKTeX distribution with the packages listed in
  the preamble, including Latin Modern and TikZ.  Run three times

    pdflatex -interaction=nonstopmode -halt-on-error surreal_space_rigidity.tex

  No external images, BibTeX, Python or shell escape are needed to typeset
  the paper.

Supplementary checks

    python3 verify.py      > verification.txt   (SymPy; about two minutes)
    python3 cube_check.py  > cube_check.txt     (standard library; seconds)
    python3 search.py      > search.txt         (NumPy and SciPy; seconds)

  verify.py uses exact rational arithmetic in Parts 2-4.  Part 3b contains the
  certificates quoted in the proof of Lemma 4.8: 108 chambers for step (i),
  56 ideals for step (ii) and 14 chambers for step (iii).  The other parts
  re-check statements that are proved in the text.  In the program output the
  three proper kinds X, Y, Z of the paper are written A, B, E.  The programs
  cube_check.py and search.py are not used in any proof: the first confirms
  the combinatorial argument at a vertex of the four-dimensional cube, the
  second looks for closed chains numerically.

Status

  Research draft.  The proofs are proposed for independent review and have
  not been refereed.  The discrete Beckman-Quarles theorem of Tyszka is used
  as a black box in Lemma 7.1, and Theorem 6.4 of the second paper is used
  for the existence statement in Theorem D.
