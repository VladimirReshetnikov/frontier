# Review of the newly supplied depth-profile report

The new input supersedes the previously strongest attachment. Its final
threshold is `40694834/24796875`, with upper endpoint
`7.630067850434815548...`, authorized depth `1293/625=2.0688`, and a
completed inherited finite theorem at `theta0=41/25`, `D0=529/256`.

## Geometry and analytic comparison

The new report already contains the special lower coordinate estimate
`1+a-2c(a)`, where `c(a)=min(1,theta/(1+a))`. This estimate and the
largest-depth interval strategy must now be attributed to the input.
Its three-way minimum formula for the special upper cap is equivalent
to maximizing the unimodal function at the interval point nearest
`Gamma/2`; it is valid.

The following strengthened mechanisms remain available in our argument:

1. Retaining the actual total `L` in the lower caps. The input freezes
   the total-depth terms at `L=3`, using `3-2v-theta` and `5/3-theta`.
   Our common row can use `max(0,L-2v-theta)` and the distinguished row
   can use `max(0,1+u-h(u),L-2v-h(v))` with
   `h(a)=min(theta,2theta/(1+a))`.
2. The exact ordered reciprocal identity makes feasibility of the
   comparison contact vector unnecessary. The input retains feasibility
   restrictions that can require weaker caps.
3. Retaining the logarithmic contribution in the derivative condition
   permits `1-mu/ell+nu beta/(1+beta L*/3)>0` in place of `mu<ell`.
4. The input retains only the constant and linear terms of the row
   expansion. Our quadratic and cubic terms remain separately affine
   in each individual deficit and preserve the sixteen-vertex argument.

A further valid optional distinguished lower term is
`(L+2)/3-theta`; its slope is `1/3`, so it preserves monotonicity and
the Lipschitz condition used by the endpoint tangent comparison. For
`L<4`, adding it gives the exact minimum over a depth stratum of the
two untruncated distinguished lower-cap branches. This term should be
included only if its use is reflected in the exact checker.

No validity gap was found in the new input's geometric cap derivations
or the inherited reflected transfer.

## Exact endpoint strictness

The new report sets

```
theta = 2/3 + (Gamma/D0)*(theta0-2/3),
kappa = D0/Gamma.
```

Thus the pair-transfer margin at `kappa` is exactly zero. This is
valid: the analytic contradiction excludes `L<=3+e`, giving the strict
inequality `D_orig>Gamma`. Therefore `lambda=D0/D_orig<kappa`, and

```
2/3+lambda*(theta-2/3)
 = theta0-(kappa-lambda)*(theta-2/3) < theta0.
```

The other branch in the clipping lemma is `1<theta0`, so its maximum
also remains strictly below the finite threshold. No rounding margin
at `kappa` is required. Any retargeted proof must preserve the strict
analytic depth conclusion and use exact rational parameters.

## Finite source and arithmetic distinction

The finite source hash is

```
5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c
```

The only change from its inherited source appends copies of each
original zero-defect-weight candidate with multipliers
`24,32,40,48,64`. There are 19 such original candidates, so this gives
95 additions whenever the retained matching is nonempty. The list is
appended after the old candidates; the fixed-candidate/universal-row
quantifier order and acceptance arithmetic are unchanged.

At the finite invocation the two depth numerators are both `16928`, so
the support budget is the constant `ceil(Q R0)` independently of the
new analytic depth authorization. With multiplier bound 64, the
principal absolute coefficient bound is

```
42840 + 81216 + 65880 = 189936,
189936 * 10^6 * Q * S^3 < 2^126 < 2^127.
```

All newly enlarged factors evaluated before promotion remain within
signed 64-bit range; for example `64*27*10^6=1728000000`.
The supplied range audit also bounds the redundant endpoint-budget
calculations and their narrowed integer quotients. The finite source's
logical proof framework is the same one already reviewed, with valid
larger nonnegative multipliers. No full native finite traversal was
started during this review.
