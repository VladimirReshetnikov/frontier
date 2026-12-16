# Robust digital complexity of pi

This archive contains a detailed research paper prepared for Vladimir
Reshetnikov, with a self-contained LaTeX source, 32-page compiled PDF, exact
verification programs, finite certificates, and a source audit.

## Mathematical outcome

Ordinary normality and simple normality of pi are **not proved**.
The main digital results are deductions from the weighted theorem in the
supplied weighted-block paper and the exact curve-period Subspace Theorem
identified in the manuscript. The archive also contains independent exact
certificates and a rate-sharpness deduction from the newly supplied
common-denominator paper:

1. **Arithmetic input, credited to the weighted-block attachment.** For a fixed finite prime set S, fixed
   coefficients alpha_j in the real curve-period field, and fixed number
   of variables, every nonzero value L = p - sum alpha_j*u_j obeys
   |L| product rho_S(u_j) > H^(-epsilon) for all sufficiently large H.
   Here rho_S removes every prime factor in S; exact cancellations and
   growing coefficients are handled by a rational-subspace descent.
2. **Uniform affine blocks.** For fixed b, C, delta > 0, all early n-digit
   blocks of (A*pi+B)/D are distinct, simultaneously for
   |A|^2*D <= b^((1-delta)*n), for sufficiently large n. B is unrestricted.
3. **Robust digital complexity.** More than any fixed multiple of log N
   edits are required to turn a long pi prefix into any comparison word
   with a fixed linear factor-complexity bound p_v(t) <= C*t at the
   relevant scales. The comparison word can be chosen after seeing pi,
   and its length is arbitrary. The theorem also applies to moving
   intervals and a uniform family of rational affine transforms.
4. **Almost maximal additive block order.** A macroscopic m-digit block
   integer V of pi satisfies gcd(V,b^m)=b^o(m), so its additive order is
   b^(m-o(m)). This gives distinct residues a*V mod b^m throughout every
   range 0 <= a < b^((1-eta)*m). Over the full additive cycle, uniform
   multipliers give EXACTLY uniform digit prefixes of every length
   t <= (1-eta)*m, eventually for each fixed eta > 0. This uniformity
   comes from the multiplier, not from pi's digit frequencies.
   Combining this with the common-denominator paper, the exact endpoint
   denominator is the square, on a logarithmic scale, of the least
   denominator of a fraction anywhere in the matching cylinder.
5. **Sharpness at the qualitative level.** Using the sparse-field theorem
   of the common-denominator attachment, the paper shows that the integer
   Subspace Theorem alone cannot force any prescribed divergent factor
   beyond log N in a general edit lower bound. The stronger field-level
   counterexample is credited to that attachment and imported explicitly.

The following construction and certificates do not depend on either imported theorem:

6. **An elementary zero-entropy construction.** Continuum many transcendental numbers have
   zero binary block entropy and zero density of ones, yet satisfy every
   fixed-sparsity, all-base separation law discussed in the earlier
   papers. A ternary construction omits digit 1. These examples are not
   claimed to satisfy the full imported theorem or the new weighted law.
   This direct construction is weaker than the field-level example in
   the common-denominator attachment; no priority for that phenomenon
   is claimed here.
7. **An exact recurrence certificate.** A three-frequency test for the
   middle ternary digit has certified threshold 23/125 = 0.184, improving
   the inspected 0.179 certificate. For its observable F and
   A_N(x) = average of F(3^n*x), the exact finite inequality is

   N_1(N;x)/N >= (23 - 125*A_N(x))/348 - 192427/(139200*N).

   The required time-average bound at x=pi is not proved.
8. **Exact finite edit bounds.** The first 65,536 binary digits of pi,
   recomputed using rigorous Machin intervals, require at least 4,653
   edits to become any word with p_v(t) <= 2*t. Corresponding lower
   bounds for coefficients 3, 4, 8, 16, and 32 are 2,687, 1,870, 825,
   369, and 167. These are finite certified results, not asymptotic data
   extrapolations or optimality claims.

## Files

- `pi_robust_digits.tex`: complete, standalone paper source.
- `pi_robust_digits.pdf`: compiled manuscript.
- `code/verify_edit_certificates.py`: exact Machin interval, digit prefix,
  disjoint forbidden-piece edit certificates, and finite template checks.
- `code/verify_ternary_threshold.py`: exact rational Chebyshev/Bernstein
  proof of the new recurrence certificate.
- `checks/`: regenerated digit enclosure, prefix, witnesses, exact
  polynomial certificates, validation logs, and attachment hashes.
- `SOURCE_AUDIT.md` and `source_manifest.json`: source provenance and
  the limits of the verification performed here.
- `ATTACHMENT_REVIEW.md`: comparison of the supplied papers and a
  detailed review of the latest common-denominator and sparse-field
  arguments.
- `Makefile`: basic reproduction commands.
- `SHA256SUMS`: checksums of the deliverable files.

## Reproduce

Run from this directory:

```sh
python code/verify_edit_certificates.py
python code/verify_ternary_threshold.py
latexmk -pdf -interaction=nonstopmode -halt-on-error pi_robust_digits.tex
```

Alternatively, run `tectonic pi_robust_digits.tex`; that compiler was used
to build the included PDF. `make pdf` selects Tectonic when available,
and otherwise uses latexmk.

The verification scripts use only Python's standard library. Do not use
Python `-O`: assertions are part of the checks, and the scripts reject
optimized execution. The paper uses ordinary LaTeX packages named in
the preamble. No external figure or input file is required to compile it.

## Scope of verification

The requested OpenAI commit is pinned as
`2c4c41bc28c6b9ea621a8ca587988cfff55c269c`. The actual solution module,
challenge-to-solution mapping, and relevant theorem statements were read.
The upstream Lean dependency graph was not rebuilt. The new asymptotic
proofs are written mathematical proofs, not new Lean formalizations.

The finite certificates are independent of that upstream theorem. Their
checking programs use exact arithmetic. The finite data do not prove a
limiting digit frequency. The paper distinguishes its advances from the
eight attachments and makes no exhaustive claim of literature priority.
