# Independent audit of the final local-envelope transfer

The reviewed final parameters are

```
theta = 81809/50000, beta = 5/2, E = 7/100,
e = 68193/1000000, d = 312107/5000000,
q = e-d = 14429/2500000,
A = 818091/1000000, b = 28/25,
ell = 629373/1000000, u = 1496491/1000000,
W0 = 571801/100000, M = 277/125.
```

## 1. Tilted diagonal dual

For a tilted support point, the positive off-diagonal coordinates p have
sum s, product P3, and diagonal d_i=L-s. The tilted tangent at an actual
depth contact w gives `sum(w_j/p_j) <= 3-beta*d_i`. Assuming `p1>=p2>=p3`,
the minimum weighted reciprocal sum subject to `0<=w_j<=M` and `sum w=L`
is `M/p1+(L-M)/p2`, provided `L/2<M<L`. This is the elementary linear
program that fills the least reciprocal first.

For a valid local product lower bound P3>=Pmin, choose positive a1,a2,c
with `a1*a2*Pmin=c^3` and `a1,a2<1`. For any positive mu, weighted AM--GM
on `a1*p1,a2*p2,p3` and ordinary two-term AM--GM on the two remaining
linear/reciprocal pairs give

```
s + mu*(3-beta*d_i)
 >= 3c + 2sqrt((1-a1)mu M) + 2sqrt((1-a2)mu (L-M)).
```

After replacing `s=L-d_i`, the right-hand bound on d_i is increasing in
L whenever `(1-a2)mu<3-M`; its derivative before division by the positive
`1+beta*mu` is `1-sqrt((1-a2)mu/(L-M))`. Thus L can safely be replaced
by `3+e`. Local variance bootstraps based on a hypothesized d_i>d are
valid because they imply `0<=g=s-3<e-d=q`. This checks the mathematical
structure of the diagonal dual; its particular dual weights and scalar
certificate remain in the separate diagonal checker.

The cap M requires `M^2>=3theta`. The final choice M=277/125 satisfies
this with margin `529/250000`; an earlier exploratory choice M=2.215
would have been insufficient at the final target and is not used.

## 2. Local variance bootstrap

Write `m=s/3`, `h_j=p_j-m`, `W=sum h_j^2`, `J=product h_j`. Expanding the
transformed product inequality gives

```
(1+beta*m)^3 (m^3-1)
 >= [(1+beta*m)^3*m-beta^2*(1+beta*m)]W/2
    -[(1+beta*m)^3-beta^3]J.
```

The coefficient of W is bounded below at m=1. If `h_j<=H`, then
`J<=HW/6`. The resulting bound is

```
W <= mathcalW(m_cap,H)*g,
mathcalW(m_cap,H)
 = 2(1+beta*m_cap)^3(m_cap^2+m_cap+1)
   / {3[(1+beta)(1+2beta)-((1+beta*m_cap)^3-beta^3)H/3]}.
```

On a bin with upper endpoint G, an existing bound `W<=Wold*g` gives
`h_j^2 <= 2W/3 <= 2Wold*G/3`, so any upward rational H satisfying the
squared comparison is valid. Set `m_cap=1+G/3`, round mathcalW upward,
and take the smaller of the old and new W constants. Each iteration
therefore proves a bound on every g<=G, and in particular on the bin.
The checker verifies positivity of every denominator.

## 3. The envelope algebra

Put `sigma2=sum_{j<k}p_j*p_k` and
`D(s)=(1+beta*s/3)^3-beta^3>0`. The transformed product inequality is
exactly

```
D(s)*P3 >= 1+beta*s+beta^2*sigma2.
```

Thus

```
product(p_j-d)
 >= (1+beta*s)/D(s) + (beta^2/D(s)-d)*sigma2 + d^2*s-d^3.
```

The coefficient of sigma2 is nonnegative throughout the domain. It is
enough to check `beta^2-d*D(3+E)>0`, which is verified exactly. Since
`sigma2=s^2/3-W/2`, the bin-wise bound on W permits the substitution
`sigma2>=s^2/3-Wbin*g/2`. Multiplication by positive D produces a
polynomial of degree at most five when compared with either `A` or
`A-b(g-q)`.

The nine closed bins cover [0,E] without gaps and split exactly at q.
The primary certificate lists six positive Bernstein coefficients in
each bin. The independent checker does not use the primary power-basis
implementation: it directly evaluates the multiplied inequality at
six distinct rational points and solves for the degree-five Bernstein
coefficients by exact rational Gaussian elimination. All 54 coefficients
agree. Further rational evaluations away from the interpolation nodes
agree as well. The least coefficient is

```
65965999148448703401297545271983506997
/405000000000000000000000000000000000000000
```

or about 0.0001628790102430832. This certifies the continuum inequality;
the rational points are used for exact polynomial interpolation, not
sampling-based acceptance.

## 4. Uniform two-gap bound and four rows

Only rows with `0<=g<=e` occur in the depth contradiction. Hence the
envelope gives the uniform lower bound

```
B=A-b*d=93522379/125000000>0.
```

All shifted coordinates are positive because ell>d, and each is at most
u-d. Dividing the three-factor product lower bound by the third factor
therefore proves the two-factor bound

```
c = B/(u-d) = 93522379/179258700.
```

This avoids a separate global unshifted-product loss coefficient.

With `delta_i=d-d_i` in [0,d], the actual gaps have the form
`p_ij-d+delta_j`. Expanding one row and discarding nonnegative terms of
degree at least two in delta gives

```
row_product >= U_i=A-b*delta_i+c*sum_{j!=i}delta_j.
```

Indeed `g_i=L-3-d_i<=q+delta_i`; the piecewise envelope then gives the
first term `A-b*delta_i` regardless of which side of q contains g_i.
We have `B<=U_i<=A+3cd`. Therefore

```
partial_delta_k log(product_i U_i)
 >= -b/B + 3c/(A+3cd)>0.
```

The exact positivity margin `3cB-b(A+3cd)` is
`1085480317882157/7469112500000000`, approximately 0.1453292232.
Consequently the product of all twelve directed gaps is at least A^4.
Their eight oriented triangular cycle products contain each gap twice,
so some corner is at least 2A. The depth contradiction is strict because
`2A-theta=1/500000>0`.

## 5. Final transfer and finite boundary

The independent transfer checker selects the smallest upward rational
ceilings on scale 10^6 by integer bisection:

```
R=3535073/1000000, G=2116531/1000000,
kappa=(8461/4096)/(2+e)=132203125/132364352.
```

It verifies every pair, row-cap, corner and defect transfer comparison,
both against the weaker convenient thresholds and against the actual
inherited finite thresholds. The narrowest reported transfer margin is
the effective-pair margin

```
146149/158837222400 > 0.
```

The resulting endpoint is exactly

```
(36450000/81809)^(1/3) = 7.6377507736323777229...
```

It improves the strongest attachment's endpoint by approximately
0.0017435299846350035, reducing that interval width by approximately
0.0555353766 percent. The final checker certifies that 7.637751 is an
outward decimal bound by cubing rational decimals.

The final conclusion still uses the inherited computer-assisted finite
alternative. Its full record audit and selected fresh arithmetic replays
are described separately in `FINITE_REUSE_AUDIT.md`. The new nine-bin
envelope was fully rechecked by two different exact implementations.
