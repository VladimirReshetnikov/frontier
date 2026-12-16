# Proof status and dependency boundary

## Main assertion

    9/2 <= v_* <= (96376078125/216324158)^(1/3).

The exact target is theta = 216324158/132203125. The new depth threshold is
Gamma = 41369/20000 = 2.06845.

## New mathematical work

- A variance estimate retaining the row mean, proved by two explicit quartic
  polynomials and independently reconstructed in the Bernstein basis.
- A decreasing ordinary-product loss coefficient, with an exact positive
  derivative polynomial.
- Three rowwise weighted AM-GM certificates.
- A maximum-depth dichotomy using the original one-contact corner cap.
- A forced total diagonal deficit zeta = 22363/10^7.
- A multiplicative twelve-gap estimate, log-concavity at fixed total deficit,
  and a stronger local coordinate cap.
- An exact local shifted-product envelope on 57 intervals.
- Final transfer at the exact paired-budget endpoint.

## New executed checks

The primary checker and an implementation importing no primary proof module
both pass. All 342 degree-five envelope coefficients agree exactly and are
strictly positive. All bootstrap steps, dual inequalities, caps, monotonicity
conditions, amplification inequalities, and transfer comparisons use rational
arithmetic. The upper endpoint has an exact rational enclosure obtained by
cubing rational endpoints.

The proof distinguishes actual depth contacts from tilted maximizers.
The improved special cap is used only in its distinguished row.

## Inherited complete finite theorem

The fixed base parameters are theta0=327/200 and D0=8461/4096.
The alternative thresholds are

    tau0 = (3705983/1048576)^3/27,
    C0   = 468627/1000000.

The original complete 125-case forest contains 17,679,990 nodes and zero
unresolved records. Its source, all primary logs, complete coverage argument,
integer-range audit, and earlier independent checks are included unchanged.

A new independent audit checks source and log hashes, parameters, every root
case, successful termination, all tree identities, cap rounding, row-vertex
determinant scales, and arithmetic envelopes. Fresh selected native case 124
and undefined-behavior-sanitized case 109 complete successfully with every
integer counter matching the inherited records.

The full forest was not rerun. An optional long GMP replay was canceled and
is not counted as completed verification. The inherited completed independent
records retain their original status.

## Transfer equality

The final paired-excursion scalar margin is exactly zero:

    2/3 + kappa*(theta-2/3) = theta0,
    kappa = D0/Gamma.

This is valid because the new depth theorem gives D_original>Gamma, so the
actual contraction lambda=D0/D_original is strictly less than kappa. The
actual cap inequality is therefore strict. All other transfer margins are
strictly positive.

## Limits of the assertion

The exact constant and extremal-body classification remain open in this
work. There is no assertion that the parameters are optimal, no
proof-assistant formalization, no new full finite traversal, and no
exhaustive worldwide bibliographic priority claim.
