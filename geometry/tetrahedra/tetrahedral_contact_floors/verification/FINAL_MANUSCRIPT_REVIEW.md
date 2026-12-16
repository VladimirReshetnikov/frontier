# Final manuscript review

Reviewed the assembled `tetrahedral_contact_floors.tex` against the frozen contact and analytic certificates and the completed scalar/finite-interface receipts on 11 December 2026.

## Mathematical and numerical consistency

- The target is `theta=8139434/4959375`, with `e=69/1000`, `Gamma=2069/1000`, and `beta=13/5` throughout the new proof. The retained finite premise is `theta0=41/25`, `D0=529/256`.
- The sharp-variance envelope uses `ell=31/50`, `u=8/5`, and the correct variance bound `W<=7203/10000<1`. Its sign conditions, degree bounds, and links to the branch-specific product envelopes agree with the certificate algorithms.
- The full row expansion includes the positive quadratic coefficient `ell-d` and the cubic term. Separate affinity is preserved; positivity and the sixteen-vertex argument are justified.
- All 51 printed parameter-table rows were parsed and compared exactly, as rational numbers, with the frozen JSON. All match.
- The geometry has 29 intervals and 51 branches. The 94 distinct branch duals have minimum rational dual margin greater than `3/10^7` and minimum derivative margin greater than `16/25`.
- The analytic count distinctions are accurate: 816 vertices; 32 distinct envelope/pair parameter sets; 204 and 223 distinct interval cells; 318 and 373 cells when repeated branch records are counted. The minimum vertex margin is greater than `1/600`.
- The strict depth conclusion is sufficient for the scalar transfer with zero conservative pair-endpoint margin: actual `lambda<D0/Gamma`. The exact upper cube is `3615384375/8139434`, and the two displayed 15-place decimal bounds bracket its positive cube root.

## Provenance and execution status

The manuscript compares against the latest supplied depth-profile bound, rather than the weaker initial reports. It accurately distinguishes newly replayed analytic certificates and independent reconstruction from the inherited complete finite traversal. The complete 125-root execution and 19,699,686-node count are attributed to the supplied archive. Fresh record/source/arithmetic audits are not described as a fresh traversal or as a second exhaustive finite proof. The selected independent finite run is correctly described as one case.

## Structural checks

No duplicate labels, unresolved source references, or missing bibliography keys were found. The closed first-depth intervals and low/high second-depth cases cover all boundaries and ties. Independent ordering of coordinates inside scalar duals is explicitly distinguished from relabeling the four geometric rows.

Two minor editorial corrections were reported to the assembling author: replace the stale description of the Sharp report as the “strongest attachment”; distinguish the base-case certified diagonal target from the actual tilted diagonal `d_0`. Neither affects the mathematical argument. No substantive proof or certificate-interface issue was found.

This is a mathematical and certificate-interface review, not a proof-assistant formalization or an independent repetition of the native finite traversal.

## Editorial completion note

Both noted editorial corrections were applied before the final PDF compilation: the transfer attribution now names the sharp-support and latest depth-profile sources, and the base-case certified target is written d_0^{base}.


## Late-input integration

The later cubic-amplification attachment was reviewed in full after this initial manuscript review. Its stronger baseline, shared methods, and useful unused extensions are now included. See LATEST_CUBIC_REVIEW.md and LATEST_CUBIC_COMPARISON.md for that additional review. The theorem and analytic certificates are unchanged; the final integrated replay additionally verifies the exact comparison and byte-identical finite inventory.
