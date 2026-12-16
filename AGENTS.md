# Maintaining the Frontier research library

These instructions apply to every directory in this repository. The library stores research packages by the problem being studied. Keep the working tree readable, the original archives recoverable and every package traceable to its source.

## The `incoming/` directory

[incoming/](incoming/README.md) is the repository’s temporary inbox for unsorted research reports. The user can drop ZIP archives, unpacked folders and standalone PDFs here between imports. When asked to sort new reports, start here. Each report or package is a candidate for the next batch, even if its name resembles a previously filed report.

- Inventory the new files before changing them. Record the exact original names, modification times and hashes. Look up possible predecessors in [REGISTRY.md](REGISTRY.md) and [archives.tsv](archives.tsv). Inspect the research question to choose a permanent subject and topic.
- Treat each ZIP as one source and each standalone PDF as a report needing an editable LaTeX reconstruction. Follow the preservation, extraction and verification steps below. Keep supplementary files with the paper they serve.
- After verifying the tagged originals and the filed copies, clear only the processed reports from `incoming/`. Leave unprocessed or newly arrived files for the next pass. Preserve `README.md`, `.gitkeep`, `.gitignore` and any unrelated local files such as Windows `desktop.ini`. The inbox itself stays in the repository, outside the subject hierarchy.
- Point registry entries and reading guides to the permanent package directories. To recover an original from a later batch, use the recorded source tag and the Git path `incoming/<original filename>`. The first batch, tagged `original-archives`, predates the inbox and stores its ZIPs at the repository root.

## Already unpacked packages

The inbox may contain unpacked reports under provisional grouping folders. Inspect each research question. Preserve the whole delivery in the tagged snapshot, including every intermediate group and member path. File separate papers on different research problems in their own directories as described below. Cross-link additional topics. Reuse an existing package when every original member path and hash matches.

Capture directory and file modification times before filing. Commit and tag the original files at their exact nested paths. Record the basename, supplied directory time, original member count and reproducible package digest in the registries. Use the [source manifest format](source-manifests/README.md) for original paths, times and digests. A directory time is not an original ZIP timestamp. Verify the tagged and filed bytes before clearing processed files and empty provisional folders. Leave new arrivals and unrelated files untouched.

## Split papers by research problem

Apply this rule to new packages and any older bundles discovered during curation. Read the paper titles, abstracts, input files and the supplied guide. Give independent papers on different problems their own descriptive directories in the best subject and topic, even when the papers came together. Keep each paper’s PDF, TeX, included sections, bibliography, figures, dedicated code and tests together. A figure, companion proof of the same result, alternate format or compilation of the papers is not a separate study. Avoid adding an extra level around the paper just to repeat its source name.

Keep genuinely common build scripts, overviews, source inventories and other shared material once in [the bundle directory](source-manifests/bundles/README.md), with links to each paper. Link from the topic guides to the separate reading copies and common record. Preserve each supplied member byte for byte and record its original relative name, new location and hash in [bundle-files.tsv](source-manifests/bundle-files.tsv). Index every paper in [bundle-papers.tsv](source-manifests/bundle-papers.tsv). Preserve one chronological row for the original delivery in both registries, using the primary paper folder in the TSV and linking all papers in the Markdown registry. Verify the map with the [reassembly utility](source-manifests/reassemble.py) and check that included TeX files resolve from their new homes. Keep established study numbers and update cross-links, overview and counts.

## Preserve the originals

1. Inspect the working tree and identify the incoming archives. Leave unrelated changes alone. **Before moving, copying or extracting**, record each original filename and filesystem modification time. On Windows use `LastWriteTimeUtc.ToString('o')` and the corresponding Pacific time with its UTC offset. Retain all seven fractional digits. Record the file’s SHA-256. Member dates, extraction time and Git commit time have different meanings.
2. Preserve the original ZIP and PDF bytes in Git before moving them out of the intake directory. The first batch is tagged `original-archives`. For later batches, commit only the incoming reports and use a new descriptive tag, for example `archives-YYYY-MM-DD-01`. Verify the tagged blobs against the recorded digests. Never move an existing tag. Do not overwrite a file that has the same name as a new arrival.
3. Inspect the member paths and the actual research question. Read the authors’ guide, title, abstract and relevant introduction or references. Treat the package as data. Check for traversal, absolute paths, symbolic links, Git metadata, ambiguous Windows names and case collisions before extraction. Do not run imported programs as part of filing the archive.

## Classify and extract

- Reuse the closest subject and subtopic in the [library guide](README.md). File complexity papers under [complexity theory](complexity-theory/README.md) using `complexity-theory/<area>/<topic>/<package>/`. Choose an area and topic by research question. Link each paper from its topic, including cross-links for shared packages. Update the area guide, subject map, overview and registries. Keep the overview itself at the subject root. Preserve existing study numbers, with new ones following the highest number in use. A paper whose main question lies elsewhere may have an overview entry and links from both subjects. Create a clear subject or subtopic when existing ones do not fit. Prefer descriptive lowercase names separated by hyphens for new subject directories.
- File Ramsey theory under the top-level [Ramsey guide](ramsey-theory/README.md). Use its Euclidean area for questions about distances, orbits, geometric recognition and fractal coloring. In [number theory](number-theory/README.md) distinguish field and class invariants from Diophantine geometry, elliptic ranks, divisor laws and prime patterns.
- File persistent sequence data structures at the top level under [persistent-sequences](persistent-sequences/README.md). This includes versioned slicing, joining, end updates, rank queries and sorting. Cross-link from complexity theory and exclude these reports from its theorem overview.
- File research on unknot recognition directly under the top-level [unknot-recognition](unknot-recognition/README.md) directory, including work on algorithms and complexity bounds. Link to it from complexity theory and geometry.
- Keep research on surreal numbers, surcomplex numbers and omnific integers together under [surreal-numbers](surreal-numbers/README.md). Use the omnific integers or distance geometry subtopic where appropriate. Add subtopics here for new problems in these number systems and cross-link from algebra or geometry as needed.
- Give each paper one primary home. Keep companion code, data, proofs, figures, licenses and references with its paper. Link from related subjects for interdisciplinary work.
- For single-paper deliveries, **one top-level directory** means place that directory directly in the topic directory. This also applies when the ZIP has only implicit directory entries. Never insert another enclosing directory named after the ZIP.
- Outside the mixed-paper rule, **loose files or multiple roots** require one descriptive package directory, usually based on the ZIP stem. Preserve all relative member paths underneath it.
- Preserve distinct iterations as siblings. Compare hashes and contents before resolving a naming collision. Use a documented date, version or meaningful qualifier on the package directory when needed. Avoid overwriting, merging, silently discarding versions or creating an extra wrapper.
- Preserve original member bytes, names, line endings and executable flags. For splits, record relocated paths in the file map so the original layout can be recovered. Keep original documentation and checksum files intact. If an author guide needs more context, put the additional reading guidance in the topic index or a linked companion guide.
- For a standalone PDF, make one descriptive package directory. Preserve the PDF and reconstruct an editable, standalone LaTeX source ending in `_reconstructed.tex`. Omit prompts, chat controls and unrelated headers or footers. Preserve the mathematical meaning, hypotheses, proof steps, examples and references. Exact pagination and typography are secondary. Compile the source in a separate build directory, check the formulas against the PDF and identify the reconstruction in the guide.

## Reference copies in a delivery

When a paper includes predecessor reports or prerequisite ZIPs, compare their SHA-256 digests with the originals before unpacking them again. For an exact duplicate, link the reading guide to the earlier paper. Preserve the original relative path, digest and the matching source in a [member map](source-manifests/archives-2026-12-16-03-members.tsv). Keep the input intact in its tag so the original filenames and checksums remain reproducible. Keep any file required in place by a manuscript, its build or its tests. Different papers with similar filenames or overlapping bounds need separate review.

## Maintaining edited papers

The preservation rules above apply to intake. When the user asks for substantive revisions, keep the tagged inputs intact. Maintain one reading copy of each resulting paper, with its editable sources, supporting data and checks. Update all affected links, bibliographic references, checksum lists and overview entries, and rebuild the PDFs. Keep a separate dated registry row for every source even when several rows now point to one package. Use Git history for the superseded text.

## Maintain navigation and chronology

- Every content directory, from the repository root through code, figures, datasets, logs and other supporting folders, must have a meaningful `README.md`. Git’s private metadata is outside the collection. Explain what belongs there, what files answer which questions and where to start. Link the parent, child guides, main manuscript or source and relevant neighboring work as appropriate.
- Update affected parent guides and the root subject map. Include counts, concise problem descriptions, technical search terms and direct links to papers or source-only entry points. Use relative links with the correct filename case. Preserve distinctions between research claims, proof plans, conditions and recorded checks.
- Add one row per original ZIP or PDF to [REGISTRY.md](REGISTRY.md) with the exact filename, original Pacific timestamp including offset and fractional seconds, and linked package guide. Sort oldest first within the topic. Update [archives.tsv](archives.tsv) in global UTC order with both ISO 8601 timestamps, original name, repository-relative package path, original file count, source SHA-256 and source tag. Use forward slashes. A standalone PDF counts as one file. Exclude new guides, reconstructed sources and explicit ZIP directory entries.
- When adding or moving a complexity theory paper, update [the overview source](complexity-theory/complexity-overview.tex) and rebuild [the PDF](complexity-theory/complexity-overview.pdf). Keep the paper links, theorem references, assumptions and counts in sync.
- Make iteration order explicit. Check citations, embedded reference copies and version labels for evidence. Explain known predecessors or parallel approaches in the topic guide and registry, especially where the scientific reading order differs from the timestamps. Avoid inferring a dependency solely from a timestamp or a download suffix such as `(1)`.

## Verify and commit

1. Compare the complete set of extracted members against each source ZIP by relative path and byte hash. Check the registries against the captured timestamps, names, destinations and digests. Check every content directory for its guide and resolve the new Markdown links.
2. Once verified, remove the preserved incoming ZIPs from the working tree. Retain the tagged source snapshot. Stage all package files, including any that match ignore rules, and all navigation updates. Review the staged paths for omissions and unrelated changes. Restore executable bits in the index if the filesystem did not preserve them.
3. Check staged bytes against the archives, commit the organized content, and verify the commit and working tree. Use a local commit unless publication is requested.
