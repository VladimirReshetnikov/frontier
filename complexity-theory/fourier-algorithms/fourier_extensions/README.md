# Finite group Fourier transforms

Two research manuscripts dated 15 December 2026 and their common predecessor.

## Reading order

1. **bruhat_fft.pdf** proves a fast upper bound for groups whose nonabelian
   composition factors have type PSL(2,q), with any fixed finite list of
   other simple factors allowed. Start with Theorem 1 and Figure 1. The
   paired transform in Section 5 explains why the result is uniform for
   arbitrary direct products.
2. **unrestricted_batches.pdf** proves the complementary direct-sum
   lower bound for any number of transforms of common order, for all
   finite groups and all choices of bases. Section 4.3 gives the
   one-matrix-block example. Corollary 9 treats unequal orders.
3. **references/finite_group_fft.pdf** is the preceding paper of
   14 December, included as supplied for the results cited in both papers.
   In particular, Sections 5 and 6 give the force identities used in the
   second manuscript.

The complexity model counts exact nonuniform arithmetic with complex
constants. Both new manuscripts are research proofs. The cited preprints
are mathematical inputs and the new arguments have not been formally
verified. The matching logarithmic exponent does not remove the
arbitrarily small positive slack in the upper bound.

## Build the new manuscripts

Both TeX files include their bibliographies and diagrams. In the
extracted directory use Tectonic.

    tectonic bruhat_fft.tex
    tectonic unrestricted_batches.tex

An initial build may download standard TeX packages. The PDFs can be read
without installing anything.

## Finite checks

Use Python 3.9 or newer, with assertions enabled. Both scripts use only
the standard library.

    python3 check_bruhat.py
    python3 check_folds.py

For a short run on two fields use the following command.

    python3 check_bruhat.py 4 5

The first script checks the two-plane computation on fields of orders
2, 3, 4, 5, 7, 8 and 9. The second checks 255 folded transforms. Both use
exact arithmetic in auxiliary prime fields. They illustrate finite
identities. The proofs of the asymptotic results are in the manuscripts.
