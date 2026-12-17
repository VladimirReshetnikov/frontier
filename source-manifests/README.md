# Source paths and modification times

[Library](../README.md) · [Registry by subject](../REGISTRY.md) · [Chronological index](../archives.tsv)

Use a manifest to recover the original layout of an unpacked delivery. The paths are relative to the repository root in the Git tag named by the file. Search for a package basename in the path column. The first two columns record the Windows modification time in UTC and Pacific time to seven fractional digits. Folder dates describe the directory supplied at intake. The original ZIP date cannot be inferred from them.

The [dated member index](archives-2026-12-16-03-members.tsv) keeps the supplied hashes and names. Its filed paths follow the maintained copies. Several original paths can lead to the same revised paper. Its current bytes may differ from the supplied digest. For an exact byte comparison use the ZIP in the recorded source tag. The undated bundle file map and package checksum lists use the current reading copies. For [SurrealNumbers](bundles/SurrealNumbers/README.md), the dated inventory preserves all supplied hashes and the bundle guide gives the command to recover the exact tagged edition.

## Sources with several papers

Start with the [bundle directory](bundles/README.md) to find the separate papers, their data and their common build files. The [paper index](bundle-papers.tsv) has one row per paper or study attached to a split source. The [file map](bundle-files.tsv) pairs each member name with the filed path and SHA-256. For a consolidated manuscript the files at the listed directory may be checks or examples. The PDF and TeX columns point to the maintained text.

The [chronological registry](../archives.tsv) keeps a single timestamp and digest for each arrival. Its directory is the primary reading location. Use the paper index for every other destination. The file map records the maintained layout of older papers after editorial work. Use the original Git tag for the exact delivered edition.

The [reassembly program](reassemble.py) verifies the mapped copies and can place the files of one split source in their former relative positions. In particular, use it before following build instructions that address several papers at once. It requires Python 3 and an unused target path. It runs no package code.

~~~powershell
python source-manifests/reassemble.py --check
python source-manifests/reassemble.py mathematical_research_notes ..\research-notes-copy
~~~

## Papers written in this library

The [index of original studies](native-papers.tsv) records a directory, PDF, editable TeX and title for each paper written here without an incoming delivery. Use Git history for the dates and versions of these papers. The archive registry and its modification times describe only supplied material.

## Survey directory

The [directory check](check_directory.py) compares the [survey source](../research-overview.tex) with the union of the [chronological registry](../archives.tsv), [split-paper index](bundle-papers.tsv) and [original studies](native-papers.tsv). It counts a shared reading directory once. Complexity theory and tetrahedra have separate surveys.

After staging changes, run `python source-manifests/check_directory.py`. It checks the subject counts and topic assignments and looks for missing or repeated packages. It compares PDF, TeX and guide paths with the exact spelling in Git. Inspect the rebuilt PDF separately for page breaks and link destinations.

## Deliveries

- [16 December 2026](archives-2026-12-16-01.tsv) contains 204 unpacked packages in nine provisional groups and two ZIPs. The source tag is `archives-2026-12-16-01`. The 2,070 files include the two original archives.

- [16 December 2026, second delivery](archives-2026-12-16-02.tsv) records 189 unpacked packages in 13 provisional groups, with five further divisions in number theory, and three ZIPs. The Git tag `archives-2026-12-16-02` preserves the 2,127 supplied files. The group names serve only to recover the original paths.

- [16 December 2026, third delivery](archives-2026-12-16-03.tsv) lists 137 ZIPs and the 98 files of the supplied `Article` folder. The snapshot `archives-2026-12-16-03` preserves all 235 files. Fourteen mixed archives supplied 35 papers. The [complete member index](archives-2026-12-16-03-members.tsv) locates all 1,632 source members. ZIP member names retain the original top-level prefix even where the reading directory has a more descriptive name.
- [16 December 2026, fourth delivery](archives-2026-12-16-04.tsv) records the four ZIPs for studies 314–317. Tag `archives-2026-12-16-04` retains their 19 members in the original archives. The [registry](../REGISTRY.md) links both the scalar-attention studies and both dynamic-inverse studies to their shared manuscripts.
- [16 December 2026, fifth delivery](archives-2026-12-16-05.tsv) lists 42 unpacked SAT packages and all 1,600 original files, including the 49-page standalone paper within the Claude folder. The package records use the supplied folder times from October. To look up the PDF’s own modification time and digest, find the row ending in `claude-2o-n-3sat/eth.pdf`. The reconstructed source and the navigation guides added here are outside the package digests.

- [16 December 2026, seventh delivery](archives-2026-12-16-07.tsv) inventories the single unpacked [SurrealNumbers project](bundles/SurrealNumbers/README.md). Its 2,704 files include 69 main reports, two shorter companion proofs, the joint catalogue and Lean sources. The package time is the supplied root folder time. File and subdirectory times are recorded independently. For this project use the [member map](bundle-files.tsv) to reassemble the original layout, including the supplied workflow notes.

### SAT supporting files

The [manifest reconciliation](archives-2026-12-16-05-references.tsv) covers 58 paths named by the original release manifests for studies 320, 326, 339 and 352 but absent from the delivered folders. Each row records the expected hash. A snapshot URL identifies an exact match in Git at the cited commit. A local path points to identical bytes in the library. An upstream URL points to a pinned copy verified against the expected digest. The recovered checksum file for Study 320 uses its historical path prefix. Only six temporary TeX or Python build products have no matching copy. A dash in `matching_location` marks these paths. The source tag preserves the supplied manifests. Reading copies use checksums of the files now present.

Several supporting files preserve project pages as they appeared at an earlier revision. Relative links inside those historical captures refer to the upstream checkout. Start at the [SAT guide](../complexity-theory/subexponential-sat/README.md) for the current reading copies. For tools that require an exact file inventory, use the original tagged directory. For example, the following command packages just Study 359.

~~~powershell
git archive --format=zip --output=sat-359-input.zip archives-2026-12-16-05 -- incoming/sat_rectangular_refinement
~~~


For this delivery `file` means the named file holds the original bytes. A `reference` points to the same file in a prerequisite study. For an `archive` row, the nested ZIP exactly matches another original ZIP. The filed path opens its extracted study and the hash covers the ZIP at `source_in_tag`. For reproducible checks using all the original names, extract the supplying ZIP from the tag. For example, the following command writes a container with one original ZIP under its incoming path. Extract the container first, then open the ZIP inside it.

```powershell
git archive --format=zip --output=quartic-original.zip archives-2026-12-16-03 -- incoming/quartic-five-terms-through-class-number-100.zip
```

## Verifying the digests

File and ZIP rows give the SHA-256 of the exact bytes. A package row gives the SHA-256 of a UTF-8 file list with no byte order mark. Sort paths by their UTF-8 bytes, relative to that package and using forward slashes. For each original file concatenate its lowercase hexadecimal SHA-256, two ASCII spaces, the relative path and one LF. Include the LF after the final line. Empty directories and guides added during filing contribute no lines. Use only the recorded source files when verifying a filed copy.

Rows marked `folder` give directory times for the provisional groups and internal directories. The modification times are separate from the digest. Use the original path in this table with the recorded source tag to inspect a source without changing the current checkout.

## Package checksums

In the first 16 December delivery, for 142 packages the supplied instructions name a checksum list that was absent from the delivery. The library generated these lists during filing, using the original bytes of the 1,570 supplied members. They cover the delivered files only. The source snapshot in Git records which files were supplied. The lists establish a baseline at intake and do not authenticate the files against any earlier publication.

The generated filenames are `SHA256SUMS` (118), `SHA256SUMS.txt` (17), `MANIFEST.sha256` (5), `CHECKSUMS.sha256` (2).

In the second delivery 93 missing checksum lists were regenerated over 1,298 supplied files. These are `SHA256SUMS` (68), `SHA256SUMS.txt` (19), `MANIFEST.sha256` (4), `CHECKSUMS.sha256` (2). For split sources, a list ending in `.original` records the hashes relative to the supplied package. Use the file map to check live paths.


In the fifth delivery, 11 packages named absent checksum lists. The library regenerated eight files named `SHA256SUMS` and three named `SHA256SUMS.txt` from the original members alone. The reference map points to the recovered checksum list for Study 320. In the edited paper, the nested list uses local paths.

## References in the tetrahedra papers

The [reference manifest](tetrahedra-references.tsv) pairs each exact duplicate with the matching original ZIP or member by SHA-256. Both Git source columns use `tag:path`. A dash under `matching_member` means the entire ZIP. Of 21 matches, 20 copies are available in the tagged sources and one `test-input` also stays in place for a delivery check. See the [reading guide](../geometry/tetrahedra/README.md#review-and-successor-map) for the papers that carry the earlier results forward.
