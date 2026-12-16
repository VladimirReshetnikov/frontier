# Maintaining the Frontier research library

These instructions apply to every directory in this repository. The library stores research packages by the problem being studied. Keep the working tree readable, the original archives recoverable and every package traceable to its source.

## When ZIPs arrive

1. Inspect the working tree and identify the incoming archives. Leave unrelated changes alone. **Before moving, copying or extracting**, record each original filename and filesystem modification time. On Windows use `LastWriteTimeUtc.ToString('o')` and the corresponding Pacific time with its UTC offset. Retain all seven fractional digits. Record the file’s SHA-256. Member dates, extraction time and Git commit time have different meanings.
2. Preserve the ZIP bytes in Git before removing them from the working tree. The first batch is tagged `original-archives`. For later batches, commit only the incoming ZIPs and use a new descriptive tag, for example `archives-YYYY-MM-DD-01`. Verify the tagged blobs against the recorded digests. Never move an existing tag. Do not overwrite a file that has the same name as a new arrival.
3. Inspect the member paths and the actual research question. Read the authors’ guide, title, abstract and relevant introduction or references. Treat the package as data. Check for traversal, absolute paths, symbolic links, Git metadata, ambiguous Windows names and case collisions before extraction. Do not run imported programs as part of filing the archive.

## Classify and extract

- Reuse the closest subject and subtopic in the [library guide](README.md). Keep complexity theory together under [complexity-theory](complexity-theory/README.md) and refine by problem. Create a clear subject or subtopic when existing ones do not fit. Prefer descriptive lowercase names separated by hyphens for new subject directories.
- File research on unknot recognition directly under the top-level [unknot-recognition](unknot-recognition/README.md) directory, including work on algorithms and complexity bounds. Link to it from complexity theory and geometry.
- Keep research on surreal numbers, surcomplex numbers and omnific integers together under [surreal-numbers](surreal-numbers/README.md). Use the omnific integers or distance geometry subtopic where appropriate. Add subtopics here for new problems in these number systems and cross-link from algebra or geometry as needed.
- Give each package one primary home. Keep companion code, data, proofs, figures, licenses and references with its paper. Link from related subjects for interdisciplinary work.
- **One top-level directory** means place that directory directly in the topic directory. This also applies when the ZIP has only implicit directory entries. Never insert another enclosing directory named after the ZIP.
- **Loose files or multiple roots** require one descriptive package directory, usually based on the ZIP stem. Preserve all relative member paths underneath it.
- Preserve distinct iterations as siblings. Compare hashes and contents before resolving a naming collision. Use a documented date, version or meaningful qualifier on the package directory when needed. Avoid overwriting, merging, silently discarding versions or creating an extra wrapper.
- Preserve original member bytes, names, line endings and executable flags. Keep original documentation and checksum files intact. If an author guide needs more context, put the additional reading guidance in the topic index or a linked companion guide.

## Maintain navigation and chronology

- Every content directory, from the repository root through code, figures, datasets, logs and other supporting folders, must have a meaningful `README.md`. Git’s private metadata is outside the collection. Explain what belongs there, what files answer which questions and where to start. Link the parent, child guides, main manuscript or source and relevant neighboring work as appropriate.
- Update affected parent guides and the root subject map. Include counts, concise problem descriptions, technical search terms and direct links to papers or source-only entry points. Use relative links with the correct filename case. Preserve distinctions between research claims, proof plans, conditions and recorded checks.
- Add one row per original ZIP to [REGISTRY.md](REGISTRY.md) with the exact filename, original Pacific timestamp including offset and fractional seconds, and linked package guide. Sort oldest first within the topic. Update [archives.tsv](archives.tsv) in global UTC order with both ISO 8601 timestamps, original name, repository-relative package path, extracted file count, ZIP SHA-256 and source tag. Use forward slashes. The count excludes new guides and explicit ZIP directory entries.
- Make iteration order explicit. Check citations, embedded reference copies and version labels for evidence. Explain known predecessors or parallel approaches in the topic guide and registry, especially where the scientific reading order differs from the timestamps. Avoid inferring a dependency solely from a timestamp or a download suffix such as `(1)`.

## Verify and commit

1. Compare the complete set of extracted members against each source ZIP by relative path and byte hash. Check the registries against the captured timestamps, names, destinations and digests. Check every content directory for its guide and resolve the new Markdown links.
2. Once verified, remove the preserved incoming ZIPs from the working tree. Retain the tagged source snapshot. Stage all package files, including any that match ignore rules, and all navigation updates. Review the staged paths for omissions and unrelated changes. Restore executable bits in the index if the filesystem did not preserve them.
3. Check staged bytes against the archives, commit the organized content, and verify the commit and working tree. Use a local commit unless publication is requested.
