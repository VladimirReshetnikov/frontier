# Source paths and modification times

[Library](../README.md) · [Registry by subject](../REGISTRY.md) · [Chronological index](../archives.tsv)

Use a manifest to recover the original layout of an unpacked delivery. The paths are relative to the repository root in the Git tag named by the file. Search for a package basename in the path column. The first two columns record the Windows modification time in UTC and Pacific time to seven fractional digits. Folder dates describe the directory supplied at intake. The original ZIP date cannot be inferred from them.

## Deliveries

- [16 December 2026](archives-2026-12-16-01.tsv) contains 204 unpacked packages in nine provisional groups and two ZIPs. The source tag is `archives-2026-12-16-01`. The 2,070 files include the two original archives.

## Verifying the digests

File and ZIP rows give the SHA-256 of the exact bytes. A package row gives the SHA-256 of a UTF-8 file list with no byte order mark. Sort paths by their UTF-8 bytes, relative to that package and using forward slashes. For each original file concatenate its lowercase hexadecimal SHA-256, two ASCII spaces, the relative path and one LF. Include the LF after the final line. Empty directories and guides added during filing contribute no lines. Use only the recorded source files when verifying a filed copy.

Rows marked `folder` give directory times for the provisional groups and internal directories. The modification times are separate from the digest. Use the original path in this table with the recorded source tag to inspect a source without changing the current checkout.

## Package checksums

For 142 packages the supplied instructions name a checksum list that was absent from the delivery. The library generated these lists during filing, using the original bytes of the 1,570 supplied members. They cover the delivered files only. The source snapshot in Git records which files were supplied. The lists establish a baseline at intake and do not authenticate the files against any earlier publication.

The generated filenames are `SHA256SUMS` (118), `SHA256SUMS.txt` (17), `MANIFEST.sha256` (5), `CHECKSUMS.sha256` (2).
