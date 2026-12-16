# Sources and attribution

The three actual attachments were read from their supplied copies. The source
manifest records their SHA-256 hashes; no source file was replaced.

| Attachment | Top-level report copied into this package | Contribution used |
| --- | --- | --- |
| tetrahedral_sharp_supports(2).zip | sources/sharp_supports.tex and .pdf | Best input endpoint; geometric framework; sharp third-moment envelope; affine pair criterion; finite engine and audit scheme. |
| tetrahedral_asymmetric_contacts(3).zip | sources/asymmetric_contacts.tex and .pdf | Full transformed-product rational dual; positive lower cap for an actual maximal-depth contact. |
| tetrahedral_depth_caps.zip | sources/depth_caps.tex and .pdf | Maximum-depth dichotomy; preservation of depth dependence; exact paired-transfer endpoint. |

The present work combines those ideas with a stronger cutoff-dependent
lower contact cap, two separate deficit boxes, full quadratic and cubic gap
terms, and a new complete finite execution at threshold 819/500 and depth
8465/4096. The paper distinguishes the inherited arguments from these changes.

## Code provenance

- `finite/verify_contacts.cpp` is byte-for-byte the supplied finite engine,
  SHA-256 `2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b`.
- `finite/run_finite.py` adapts the supplied execution driver by changing its
  default parameter tuple. The acceptance engine is unchanged.
- `finite/audit_new_finite.py` adapts the supplied independent arithmetic and
  complete-record audit to the newly executed parameters. Constants, cap
  rectangles, rounding, determinant scales, integer ranges, and case records
  are reconstructed over the rationals.
- `analytic/sharp_polynomials.py` and `analytic/sharp_interpolation.py` are
  the supplied sharp polynomial and independent interpolation implementations,
  renamed for a self-contained package. Their new certificate data use the
  present parameters.
- The three-dual/transfer checker, independent rational dual audit, full row
  expansion and two-box checker, independent vertex audit, and unified replay
  implement the new synthesis. Numerical exploration is not required to replay
  any certificate.

## Published primary sources checked for context

1. G. D. Chakerian, *Minimum area of circumscribed polygons*, Elemente der
   Mathematik 28 (1973), 108–111, Corollary 5.
   <https://doi.org/10.5169/seals-29458>.
   The primary journal scan supplies the general bound n^(n−1).
2. A. Kanazawa, *On the minimal volume of simplices enclosing a convex body*,
   Archiv der Mathematik 102 (2014), 489–492.
   <https://doi.org/10.1007/s00013-014-0616-6>.
   The author's institutional record confirms the general bound and bibliographic data.
3. D. Galicer, M. Merzbacher, and D. Pinasco, *The minimal volume of simplices
   containing a convex body*, Journal of Geometric Analysis 29 (2019), 717–732.
   <https://arxiv.org/abs/1707.03246> and
   <https://doi.org/10.1007/s12220-018-0016-4>.
   The primary manuscript discusses the three-dimensional problem and the
   parallelepiped ratio 9/2.
4. R. Schneider, *Convex Bodies: The Brunn–Minkowski Theory*, second expanded
   edition, Cambridge University Press, 2014, Chapter 5. Standard reference for
   mixed volumes; inherited conventions are reconstructed where used in the paper.

Literature checks provide context and attribution. The numerical comparison
is with the three supplied reports, not an exhaustive bibliographic claim.

