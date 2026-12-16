# Proof modules for T09

[Project and build instructions](../README.md) · [Public module](../EnclosingTetrahedron.lean) · [T09 manuscript](../../tetrahedral_star_contacts/star_contacts.pdf)

Start with [TemplateAndMain.lean](TemplateAndMain.lean) for the final statements. For the geometric foundations, follow the modules below. The section and equation numbers follow [the paper](../../tetrahedral_star_contacts/star_contacts.tex).

| Module | Role in the argument |
| --- | --- |
| [Certificates.lean](Certificates.lean) | Defines the rational constants, the functions `C_fun` and `gamma_fun`, and the numerical comparisons used to close the certificate in Section 8. |
| [FourierMotzkin.lean](FourierMotzkin.lean) | Develops support functions, separation, and Fourier–Motzkin elimination. Proves closure properties for half-space representations and decreasing polytope approximation of compact convex bodies. |
| [PolytopeVolume.lean](PolytopeVolume.lean) | Uses orthogonal slicing to define face volumes, differentiate volume under Minkowski addition, and derive vector-area cancellation and the pyramid formula. |
| [MixedVolume.lean](MixedVolume.lean) | Develops mixed area `V2` and mixed volume `V3`, including symmetry, multilinearity and monotonicity. Computes the reference tetrahedron and cuboctahedron data and proves `mixedVolume_inclusion_bound`. |
| [Normalization.lean](Normalization.lean) | Defines the minimum-volume problem. Proves existence, facet-centroid contact (Lemma 2) and affine normalization to `P_tet ⊆ K' ⊆ S_tet` with `minEnclosingVol K' = 72`. |
| [DirectionalBounds.lean](DirectionalBounds.lean) | Derives the four tilted stars, intercept and centroid estimates, mixed-volume comparison and initial localization in Sections 3–5 (Lemmas 3–5). |
| [TemplateAndMain.lean](TemplateAndMain.lean) | Proves the barycentric cap and improved width bound in Section 6. Establishes the template inclusions in Section 7 (Lemma 8, equation 19), closes Theorem 1 using the estimates of Sections 7–8 and proves the cube result of Section 9. |
| [Audit.lean](Audit.lean) | Imports the public module and prints the axiom dependencies of the general bound and the exact cube theorem. |
