# Why a scaled table suffices

[Preprint v1.2](output/pdf/binary-logarithms.pdf) · [Algorithm and dependencies](paper/overview.tex) · [Lean statement](formal/BinaryPT/PublicStatement.lean) · [中文导读](GUIDE.zh.md)

Fix the field $F=\mathbb F_{2^n}$ in a supplied power basis. Given nonzero $g,h$, the problem is to compute $\operatorname{ord}(g)$ and the least nonnegative exponent taking $g$ to $h$, or a certificate that no exponent works. The base can generate a proper subgroup.

## 1. The ambiguity we can afford

Write $M=2^n-1=S_0L$, where $S_0$ includes the full powers of the small primes removed by trial division. We do not need to factor $L$. Imagine fixing a generator $\gamma$ of the group for exposition. The algorithm only needs to recover

$$
x_g=\kappa\log_\gamma g,\qquad x_h=\kappa\log_\gamma h\pmod L
$$

with the **same** unknown unit $\kappa$. The equation $x_g X=x_h\bmod L$ is then equivalent to the required equation on the large component. Put $r=\gcd(x_g,L)$. That component has period $L/r$ and is solvable exactly when $r$ divides $x_h$. This also covers a nonunit $x_g$.

## 2. Decoding a common power

For the basic algorithm, take $d=2n$, a power of two $s\ge32d$ of order $n$, $q=s^2$ and $J=\mathbb F_{q^d}$. In [Theorem 2.1](paper/interpolation.tex), $\beta$ has degree $d$ over $\mathbb F_q$. The input to the decoder consists of values $\lambda(1+\beta z)^x$ on a subset cut out by one trace condition. Both $x$ and the common nonzero multiplier $\lambda$ may be unknown.

The first interpolation bounds the possible values of the two halves of every base-$q$ digit. A simultaneous shift puts the digits in a range where the second interpolation reads them exactly. Uniqueness also proves that the ratios of the selected linear factors generate $J^\times$. This statement is proved before using the curve or any relation matrix.

## 3. Constructing the table

[Section 3](paper/parameters.tex) chooses an ordinary elliptic curve and a point $P$ with $q$-power Frobenius translating it by a point of order $d$. Its horizontal coordinate $\alpha$ has degree $d$. Put $\beta=1/\alpha$. The desired table gives logarithms of $(\alpha+z)/(\alpha+z_0)$ up to a common unit.

[Section 4](paper/circles.tex) uses plane sections of an elliptic quartic to write a homogeneous system over $\mathbb Z/L\mathbb Z$. It exhibits a solution in terms of genuine logarithms. This is an existence argument, so the computation can still start without knowing any of the logarithms.

The main issue is what an arbitrary solution reveals. [Proposition 5.1](paper/secants.tex) makes all the two-by-two minors of two relevant scalar projections vanish. It pairs lifts at precision $L^2$. Products of two errors divisible by $L$ disappear. The crucial norm is exactly $L$ times a unit at that precision. Cancellation gives the comparison modulo $L$. The incidence calculation includes tangent planes when the projectivities coincide.

The true projected vector is primitive by the generation argument of Section 2. Taking a Bézout combination of its coordinates in the minor identities shows that the projected solution module is a single free line. Other kernel directions are allowed. [Section 6](paper/solution.tex) computes a primitive generator over the composite ring.

## 4. Returning to the input field

Choose the conceptual logarithm on $J$ by composing the norm to $F$ with $\log_\gamma$. Write $N=|J|-1$. For each $w=g,h$, the available table $b_z$ gives

$$
w^{S_0b_z}=\left(\frac{\alpha+z}{\alpha+z_0}\right)^{(N/L)x_w}.
$$

The denominator becomes the unknown multiplier in Section 2. Exact decoding and division by $N/L$ recover $x_w$ in the interval $[0,L)$. The small prime powers are handled by digits. Combining the components gives the order $e$ and the least solution, or the two checks $g^e=1$ and $h^e\ne1$.

## 5. Where the faster bound enters

The basic construction ends in [Section 7](paper/cost.tex). The improvement in [Sections 14–21](paper/adaptive.tex) changes how relations are applied and selected. A failed power comparison locates a violated row among at most three grids. The algorithm reuses the inverse of a growing pivot matrix. It accounts for nonunit pivots and precision changes in the composite ring. [The time calculation](paper/budget.tex) and [two extractions for space](paper/projector.tex) give the stated simultaneous bounds.

For a first audit, compare the [public single-tape problem](formal/BinaryPT/PublicStatement.lean) with the [independent bit-level version](bare/BitDLPStatement.lean), then read [Section 29](paper/checks.tex). The multitape exponents require a separate mathematical review. The [singular-grid example](paper/stationary.tex) explains why simply choosing an arbitrary preimage can give a wrong ratio.
