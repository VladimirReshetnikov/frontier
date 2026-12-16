# Independent review of the final scalar transfer

The root package's `scalar_transfer.py` and `scalar_independent.py` were read
and executed at the frozen values

    e=69/1000, Gamma=2069/1000,
    theta=8139434/4959375,
    theta0=41/25, D0=529/256.

Both pass. Their exact margin dictionaries and certified endpoint intervals
agree identically. Every finite-interface constant (theta0,D0,R0,Rhat0,tau0,C0)
was compared exactly with the freshly audited supplied 125-root finite theorem.
The receipt is `verification/final_scalar_interface_audit.json`.

## Exact data

    kappa=66125/66208,
    R0=35379/10000, Rhat0=1854879/524288,
    tau0=236364902385199757/144115188075855872,
    C0=235747/500000,
    R=35387/10000, G=265551/125000.

The first module discovers upward rational roots using integer bisection and
integer square root. The second reconstructs both roots by a separate exact
bisection routine. All final acceptance comparisons are Fraction/integer
operations. The first module's Decimal arithmetic only suggests a display and
endpoint enclosure; the enclosure is accepted only after exact cubing. The
second module independently reconstructs that enclosure without Decimal.

The pair endpoint is exactly saturated. Its use is sound for the same reason
as in the supplied report: the analytic theorem must establish the strict
D_original>Gamma. Then actual lambda=D0/D_original<kappa, and the clipped-pair
bound is strictly below theta0 because its nonconstant branch has positive
slope theta-2/3 and its constant branch is 1<theta0.

The remaining margins are strictly positive:

    Gamma-D0 = 83/32000,
    R^3-27theta = 11685263987/529000000000000,
    (G+3)^2-16theta = 241174787/24796875000000,
    theta0-theta(1+2kappa)/3 = 36920807/246262725000,
    corner margin = 152204813900909458217784931679 /
                    4534729988608000000000000000000,
    raw defect margin = 16664691681/43834992640000.

The transfer uses the slightly weaker corner threshold theta0 and raw defect
threshold R0-1-D0. The supplied finite theorem proves stronger outward
thresholds: tau0-theta0>0 and C0-(R0-1-D0)=1/4000000. These thresholds have not
been confused or silently substituted.

The defect-budget monotonicity still has its geometric justification. Since
1+D_original<=r<R, the actual lambda satisfies lambda(R-1)>D0. Hence the
polynomial lambda^2(R-1)+D0(1-2lambda) increases on the interval from the actual
lambda to kappa. The exact data also satisfy R-1-Gamma=4697/10000>0.

## Endpoint and comparison

    U^3=729/theta=3615384375/8139434,
    7.629921860107262 < U < 7.629921860107263.

The exact cube tests establish that enclosure. Relative to the newly supplied
upper endpoint 7.630067850434815548..., the decrease is
0.0001459903275532512966..., removing approximately 0.00466412661096 percent of
the old interval width above 9/2.

No scalar-code or finite-interface issue was found. This scalar audit does not
itself prove the new analytic depth authorization; that remains the separate
contact, envelope, and vertex certificate dependency.
