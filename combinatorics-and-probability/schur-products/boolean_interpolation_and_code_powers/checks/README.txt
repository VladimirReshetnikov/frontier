Finite checks for binary polynomial evaluation
==============================================

Run Python 3.10 or later from this directory.
    python3 check_rm.py
The program needs only the Python standard library. The archived output
is checks.txt. The optional --quick flag reduces the Monte Carlo counts.

Exact calculations
------------------
The code enumerates every subset of the alphabet of 2^k evaluation rows.
For each fixed subset of size s, exactly s! S(n,s) ordered samples use
that subset as their support, where S is a Stirling number of the second
kind. Inclusion-exclusion computes this integer. Reduced row echelon
form identifies the labeled row space, hence the polynomial relation
space by taking the orthogonal complement. The mass of a particular
j-dimensional row space for an independent fair n-by-D matrix is
    2^(-nD) * product_(i=0..j-1) (2^n-2^i).
Summing the smaller of the two masses over the attainable row spaces
gives one minus total variation distance. The two smallest cases are
also checked by enumerating individual ordered samples. Degree one
reproduces the uniform matrix exactly. The cubic examples at k=3,4
exhibit the large finite discrepancy possible at small k.

Simulations
-----------
Each record includes the pseudorandom seed, dimensions, number of
trials, theoretical fair-matrix full-rank probability, and complete
histogram of the observed polynomial nullity D-rank. The counts in
these simulations describe nullity only. Each experiment constructs the
evaluation vectors in the actual monomial basis. The elimination routine
is checked against ordinary reduced row echelon form on 500 further
seeded matrices.

The iid experiment samples points with replacement. The distinct
experiment samples without replacement from all 2^k points, including
zero. They can be coupled with discrepancy probability at most
n(n-1)/2^(k+1). This bound tends to zero in the theorem's degree range,
but at the smaller parameters repeated points visibly affect the iid
histograms. The precision of each simulation is limited by the
reported trial count. The proof establishes the asymptotic law.

Distance and pair probabilities
-------------------------------
Run python3 check_distance.py to reproduce distance_checks.txt. This
deterministic calculation enumerates every anchored cubic polynomial
in four variables to compute the full-cube weight distribution. It also
checks all four joint output cell counts for every pair of anchored
cubics in three variables, and computes the bias of every binary 3-by-4
bilinear form from its values. These finite checks test identities used
in the distance argument; the asymptotic conclusions use the proof.
