# A single missing dyadic prime-sum filter

Research note, 28 November 2026. This addresses the even-chain, single odd-index deletion part of ProveIt's question `ana:q:dyadic`, with exact finite reduction, a certified strict counterexample, and a sharp asymptotic at fixed offsets from the end. All new minimax arguments are unconditional; the sharpness statement over actual Dirichlet zeros uses the upstream GRH theorem.

## Contents

- `dyadic_deletion.tex` — self-contained LaTeX article, with proofs and source links.
- `dyadic_deletion.pdf` — compiled 10-page article.
- `verify_witness.py` — standard-library-only exact rational certificate for n=26, j=23 (zero-based indices). No floating-point arithmetic in assertions.
- `witness_certificate.txt` — output of the executed certificate.
- `SHA256SUMS` — checksums of the above four files and this README.

Reproduce the finite check: `python3 verify_witness.py`. Compile the article: `pdflatex dyadic_deletion.tex` twice. The PDF was rendered and inspected, and the second LaTeX run had no undefined references or overfull boxes.

The finite witness is not a claim that 26 is the smallest even n with a strict loss. The scalar criterion covers all interior odd deletions in even chains but does not classify every finite active-set transition in closed form. The asymptotic theorem proves the exact eventual minimizer and limiting loss for each fixed interior offset. The new proofs have not been formalized in Lean. Novelty has been checked against the directly relevant repository section and a targeted literature search, but priority is not certified. No repository write was performed.
