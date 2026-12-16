# Sources and provenance

## Supplied reports

The three archives were read directly from the attached files. Their ZIP
hashes and the hashes of the selected manuscripts are recorded in
`verification/input_provenance.json`.

| Original archive | Manuscript | Reference |
|---|---|---|
| `tetrahedral_local_envelopes(2).zip` | Tilted Supports and Local Product Envelopes for Tetrahedral Enclosures | [Depth-cap refinement](../tetrahedral_depth_caps/README.md) and [reference map](../../../source-manifests/tetrahedra-references.tsv) |
| `tetrahedral_tilted_variance(1)(2).zip` | Tilted Variance and a Stronger Tetrahedral Enclosure Bound | `sources/tilted_variance.pdf` and `.tex` |
| `tetrahedral_tilted_variance(3).zip` | Joint Tilted-Support Inequalities for a Sharper Tetrahedral Enclosure Bound | `sources/joint_tilted_variance.pdf` and `.tex` |

The two tilted-variance reports appear in the [source guide](sources/README.md).
The tagged archives preserve all three reports and their supporting files.
The new paper is self-contained apart from standard mathematical background
and the fully included exact finite computation.

The original local-envelope archive also contains the earlier report
*Reflected Contact Hulls and Stronger Tetrahedral Enclosure Bounds* and the
finite verifier. The source at
`inherited/reflected_contact_hulls/code/verify_contacts.cpp` was reused byte
for byte. The new complete execution uses a larger finite-domain parameter
than the prior report. Earlier run logs are not substituted for this run.

## Published context

The bibliography in the paper identifies the primary sources and direct
DOI or author/institution links. The main background sources are Chakerian
(1973), Klee (1986), Kanazawa (2014), Schneider (2014), and Galicer,
Merzbacher, and Pinasco (2019; arXiv:1707.03246). The new numerical result is
compared explicitly with the three supplied reports. No exhaustive
bibliographic priority claim is made.
