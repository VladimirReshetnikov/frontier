# Barriers and further inequalities for the enclosing tetrahedron problem

For a convex body K in R^3 let m(K) be the minimum volume of an enclosing tetrahedron and
v_* = sup m(K)/|K|.  Best known (supplied manuscripts): 9/2 <= v_* <= 1125/188 = 5.98404
(`tetrahedral_reflections`, cited as [R]).

**This report does not improve the upper bound.**  No computer-assisted bound is claimed.
It shows how far the two methods behind the recent bounds can go and adds inequalities.

## Contents and status

| # | statement | status |
|---|---|---|
| 1 | Barrier (Theorem 1). For the unit cube and the minimal enclosing tetrahedron S_0(1/2,1/2) the quantity H that both methods bound from below equals 5, while |K|/|P| = 6; on the whole family S_0(t,t') it is 5 + |t-t'| + |t+t'-1|.  This holds for the gap-product construction ([GP]...[CP]) and for the reflected-simplex construction of [R].  Hence neither method can prove more than |K|/|P| >= 5, i.e. v_* <= 27/5. | proved by hand (Propositions 7, 8, 10, Corollary 9); also confirmed numerically (`cubefamily.py`, `cube_refl.py`) |
| 2 | Inequalities in the gap-product frame: relation-weighted corner (Prop. 2; exact case = direct contact of [CP]); facet star (Prop. 4; the same tetrahedron is the "direct inequality" of [R] in its frame, found independently); form without the contact heights d_m (Cor. 5); facet-tangent star (Prop. 6). | proved by hand; checked numerically; not implemented in a verifier |
| 3 | Limits of the linear programs, gap-product frame: 4.3744 (groupings+stars), 4.498 ([CP] system), 4.507 (all relations among arcs and tangents), 4.515 (with facet stars), 4.543 (all relations among the 14 arc, tangent and facet normals).  Complete relaxations at test matrices: 4.56-4.58 (arcs+tangents), 4.64-4.79 (with facets and contact conditions). | numerical |
| 4 | Frame of [R]: its limit 4.512163 reproduced; no gain from any four-plane relation among arcs and facets at the limiting diagonal shape; complete relaxation 4.520 there; with the supporting planes of the determinant maximisation (skew part 0) 4.593. | numerical |
| 5 | The body K(s) = {-1/2 <= z_i <= 1, z_i+z_j >= -s}: for s = 0.2745 no tetrahedron smaller than S_0 was found, H = 4.647, |K|/|P| = 8.92.  Suggests that the barrier of item 1 is near 4.65 (v_* <= 5.81) for both methods.  For s >= 1/2 minimality of S_0 is rigorous. | numerical (except s >= 1/2) |

**Not achieved:** a bound below 1125/188, and the conjecture v_* = 9/2.  By item 1 the conjecture
cannot be proved by bounding H alone.

## Files

- `tetrahedral_barriers.tex`, `tetrahedral_barriers.pdf` - the report.
- `cubefamily.py` (+ `cubefamily_05_05.out`) - cube with non-corner minimal tetrahedra, gap product, corner and facet-star inequalities.
- `cube_refl.py` (+ `.out`) - the same configurations in the frame of [R].
- `obstruction.py`, `explore/obstruction_fine.out` - the bodies K(s).
- `explore/` - gap-product frame: `facet.py` (LP with the 14 normals), `four.py`, `full.py` (complete relaxation),
  `ms4.py`, `ms5.py`, `ms6.py` (searches) with logs and matrices; helper modules from our previous report.
- `refl/` - frame of [R]: `reflect.py`, `relax.py`, `reflect_tan.py` with outputs.
- `unfinished/` - NOT part of any claim.  (a) `tv2.cpp`, `replay2.py`, `idtest.py`, `c2.txt`: our verifier for
  fixed-weight relation-weighted corners; its run for the target 437/100 was stopped after 9 of 128 parts when [CP]
  arrived.  (b) `verify_r.cpp`, `replay_cp.py`, `drive.sh`: the verifier of [CP] with the target as a compile-time
  constant and a partition into restartable parts; a run for 285/64 (which would give 576/95) was stopped after 9 of
  64 parts when [R] arrived.  Both are kept only in case the code is useful.
- `SHA256SUMS`.

All scripts need numpy and scipy and are floating-point explorations, not proofs.  The proofs are in
Sections 3 and 4 of the report.

## Suggestions that follow from the numbers

1. [R] is at the limit of its inequalities; the first-order conditions of its determinant maximisation
   (the forms w_i = (B^{-1}+Omega)u_i with h(w_i) = w_i.q_i) are the unused information (4.512 -> about 4.59 at the
   limiting shape when Omega = 0).
2. In the gap-product frame (the frame of [CP], which already has tangent planes) the facet stars and the other
   facet relations lift the LP limit to about 4.54.
3. Both routes end at 5 (rigorously) and probably near 4.65; beyond that a different idea is needed.
