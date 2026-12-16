# Paired actions and Gaussian normalization

[Topic](../../../games-and-optimization/games/README.md) · [Theorem overview](../../../complexity-overview.pdf) · [PDF](../../../games-and-optimization/games/three_player_equilibrium/paper.pdf) · [TeX source](../../../games-and-optimization/games/three_player_equilibrium/paper.tex)

Part III of the cubic game manuscript gives the affine correspondence. The local [paired-action materials](three_player_games/README.md) contain the construction, examples and checks.

## Gaussian moments with hard normalization

**Read:** `isotropic_normalization/gaussian_moment_hierarchy.pdf` (12 pages).

For every `n,L >= 1`, rational `0 < eta <= 1/2`, and real matrix
`A in [-1,1]^(n x n)`, the second paper constructs an explicit real-analytic
potential `U_A` on `R^(2Ln)` with known unique minimizer zero, `U_A(0)=0`,
and Hessian bounded everywhere between `(1-eta) I` and `(1+eta) I`.

Its probability law agrees **exactly** with the standard Gaussian on every
joint polynomial of total degree less than `4L`. Thus it is exactly centered
and isotropic. Nevertheless its Gaussian-relative normalizer and each
designated next coordinate moment satisfy

    Z_A = 1 + lambda * perm(A),

    E[X_1^(4L)] / (4L-1)!! = 1 - rho_L + rho_L / Z_A,

    rho_L = 2^(4L) / binom(4L,2L)^2,

with explicit positive rational `lambda`. The description length and
precision needed to recover a 0-1 permanent are polynomial in `n,L` and
the parameter bit lengths. Both scalar answers are rational when `A` is
rational.

The proof combines a positive Gauss-Legendre quadrature feature with a
parity argument on blocks of `2L` coordinates. Nonpermutation terms have
at least two odd blocks. A test polynomial needs total degree at least `4L`
to cancel both blocks. The exact first quadrature error supplies the
displayed next-moment identity.

### Elementary specialization

The case `L=1` requires only rational parameters, exponentials and a logarithm.
Write `q(t)=t exp(-t^2/2)`, `z_j=q(x_j)q(y_j)`, and

    H_A(x,y) = product_i [(1/n) sum_j a_ij z_j] * product_j z_j,
    delta = eta/(128 n^2),
    U_A(x,y) = ||(x,y)||^2/2 - log(1 + delta H_A(x,y)).

All joint moments through degree three are Gaussian, and

    Z_A = 1 + [delta/(27n)^n] perm(A),
    E[X_1^4]/3 = 5/9 + 4/(9 Z_A).

This achieves the simultaneous hard normalizer and exact whole-law isotropy
proposed as a further extension in the inspected
`gaussian_inference_research` package. The general hierarchy retains the hard
normalizer while matching all lower joint moments.

Classical #P-hardness of the 0-1 permanent gives exact and specified
fine-precision hardness without the recent claimed lower bound. Accepting
the `web` catalog's AF-V01/AF-V05 gives a lower bound of
`n^(Omega((log n)^(1/3)))` for exact arithmetic/rational circuits. The border
conclusion for the polynomial normalizer additionally uses AF-V02. These
claims concern the parameter-to-answer map, not algorithms furnished with an
integration oracle or unrestricted transcendental primitives. They do not
claim constant-accuracy sampling hardness: a known Gaussian approximates
the constructed law in total variation.

An accompanying rigidity proof explains the sharp endpoint: under the
stated integration-by-parts conditions, a centered isotropic positive
density must be Gaussian if its potential Hessian is everywhere above the
identity or everywhere below it. Therefore a non-Gaussian isotropic example
must have an eigenvalue below one somewhere and an eigenvalue above one
somewhere. These need not occur at the same point or involve an entire
Hessian matrix on one side of the identity.



[PDF](isotropic_normalization/gaussian_moment_hierarchy.pdf) · [TeX source](isotropic_normalization/gaussian_moment_hierarchy.tex)

## Resources

- [isotropic_normalization](isotropic_normalization/README.md) · Gaussian moments and their normalizing constants
- [metadata](metadata/README.md) · Source details and diagnostic information
- [three_player_games](three_player_games/README.md) · Code and worked examples for the paired-action construction
- [Makefile](Makefile) · Build and verification targets
- [requirements-verification.txt](requirements-verification.txt)
