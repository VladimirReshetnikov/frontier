# Positive matrix lifts with squarefree polylogarithmically smooth determinants

Research packet, 28 November 2026.

**Main result:** Given Dirichlet GRH, every invertible 2×2 matrix modulo sufficiently large q lifts to a strictly positive primitive integer matrix of squarefree determinant, all prime factors lying between X/2 and X for X=(log q)^A, any fixed A>2. The determinant has exactly 6k distinct primes with k=ceil(κ log q/log log q), κ>2/(A−2). The lift uses six prime blocks, four fixed shears and a bounded prefix. The theorem gives polynomial height, robust deletions and batches of pairwise coprime determinants. A second theorem proves the sharp asymptotic half-weight erasure barrier for the prime-word model.

## Contents

- `prime_matrix_lifts.pdf` — compiled research manuscript with full mathematical arguments, including the smoothed explicit formula and the unconditional matrix chart.
- `prime_matrix_lifts.tex` — self-contained LaTeX source.
- `verify.py` — exact finite verification, positive word generation, prime subset-product search, and certificate replay (Python standard library).
- `verification.txt` — transcript of the finite verification run.
- `certificates.json` — three explicit positive integral lifts modulo 2310; all 54 prime factors are distinct and avoid ten forbidden primes.
- `SOURCE_MAP.md` — inspected GitHub paths, blob hashes and dependency boundary.
- `LEAN_ROADMAP.md` — proposed formalization modules and obligations, not a compiled proof.
- `SHA256SUMS` — checksums of payload files.

## Reproduce

Run `pdflatex -interaction=nonstopmode -halt-on-error prime_matrix_lifts.tex` twice. Run `python3 verify.py` for finite algebra tests and regenerated certificates. Verify checksums with `sha256sum -c SHA256SUMS` before regenerating the certificates or rebuilding the PDF (PDF metadata may change on rebuild).

## Scope and status

The supplied GRH theorem is taken as input; the proof has not been independently replayed in this session. The mathematical derivation uses standard explicit-formula facts in addition to the source theorem, and is not kernel checked. The finite examples use a convenient cutoff and are not experimental confirmation of asymptotic constants. The scalar smooth-product principle has known antecedents, including in the existing ProveIt article; novelty is proposed for the combined positive matrix lift, fixed word and disjoint determinant conclusions, not certified by an exhaustive literature review. No repository changes were made.
