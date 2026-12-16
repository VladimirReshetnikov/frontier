# Finite contact alternative at theta_0=409/250

## Completed status

The constants and arithmetic audit passed. All 125 new roots were executed
successfully, with 20,431,471 visited nodes, maximum depth 39, and zero
unresolved cases. The complete-record audit passed after the execution;
see `finite_audit.json` and the records in `finite/`.

From the package root, run `python3 code/audit_finite.py --records
verification/finite --output verification/finite_audit_replay.json` to audit
the delivered records. This audit is distinct from rerunning the primary
C++ computation. A failed root, partial manifest, or selected successful
case would not certify the finite statement. The analytic depth theorem
is separate and is not an assumption of this algebraic computation.

## Precise finite statement

Set

    theta_0=409/250,
    D_0=8461/4096,
    R_0=707/200=3.535,
    Rhat_0=3706717/1048576,
    tau_0=Rhat_0^3/27
         =50929368303846103813/31128880624384868352,
    C_0=469327/1000000.

The five cap rectangles, in units 10^(-6), are

    (636000,510186), (510186,636000),
    (597100,558049), (558049,597100),
    (558200,558200).

Independently choose one rectangle for each complementary pairing
(01,23), (02,13), (03,12), giving 125 cases. Let c_ij=c_ji be the six
resulting coordinate caps. Let

    a_0>=a_1>=a_2>=a_3>=0,  sum_i a_i=D_0,
    Y_ii=0, N_ij=Y_ij-a_j for i!=j,
    sum_{j!=i}Y_ij=1+D_0,
    (1+a_i)^2<=3*theta_0,
    max(0,a_i+a_j-c_ij)<=Y_ij
       <=a_j+min(1,theta_0/(1+a_i)).

For {i,j,k}={0,1,2,3}\{m}, define

    T_m=Y_ij*Y_jk*Y_ki + Y_ik*Y_kj*Y_ji.

The finite assertion is

    max_m T_m>=tau_0
    OR
    sum_{i<j}(a_i*a_j-N_ij*N_ji)_+>=C_0.

The thresholds are outward:

    tau_0=1.6360809409879803212002... > theta_0,
    C_0=0.469327 > R_0-1-D_0=0.469326171875.

## Exact cover derivation

If b,c>=0 satisfy (1+t*b)(1+(1-t)*c)<=theta_0 for all t in [0,1],
then b,c<=theta_0-1=.636. If their maximum is at most .5582, the central
square applies. Otherwise orient the larger excursion first:

- For .5582<=b<=.5971, use t=1/2 and b>=.5582 to obtain
  c<=7138/12791<558049/10^6.
- For .5971<=b<=.636, use t=643/1000 and b>=.5971 to obtain
  c<=2520647000/4940649021<510186/10^6.

The central threshold is a rational upper rounding of 2*(sqrt(theta_0)-1),
verified by squaring. This constructs a closed cover; the central square,
the two long rectangles and their transposes include every boundary.

## Scope of the native arithmetic audit

The unmodified source has SHA-256

    2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b.

The invocation parameters are

    FIRST LAST 409 250 16922 8192 16922.

Assertions must remain enabled. Q=2^20, S=6Q, DQ=2166016, RN=35350,
CN=469327, gnum=349031, and gden=164750. Since GN=DN, the first face
budget endpoint equals the uniform budget. Thus the returned budget
min(full,max(endpoint1,endpoint2)) is exactly Rhat_0*Q. The generic budget
code does not introduce a geometric or analytic premise into the finite
statement at these parameters.

All contracted valid depths are in [0,DQ]; D<2.1, 1+D<3.1, C<1, and Rhat<4.
Each row vertex is nonnegative and sums to <3.1S. There are at most two
selected matching edges, k_i<=3 and mu<=16. The residual of 27 times a corner
cycle sum minus a budget cube is bounded in magnitude by 1700S^3.

Absolute intermediate term bounds, without using cancellation, are:

- Initial weighted corner terms: 42840*10^6*Q*S^3.
- Cached defect expression: less than 47*10^6*Q*S^3.
- Its largest coefficient 27*mu gives at most 20304*10^6*Q*S^3.
- Each depth coefficient: less than 6440*10^6*S^3.
- All depth allocation corrections together: at most 40572*10^6*Q*S^3.

Their sum is less than

    105000*10^6*Q*S^3
    =27418437588859789682336071680000000000
    <2^125<2^127.

The projected-row defect stage is less than 67*10^6*Q*S^2<2^92, and the
interval-defect stage is less than 2^65. All large source products are promoted
to signed 128-bit arithmetic before multiplication can overflow signed64.

The support budget's auxiliary argument pairs are (16922,16922) and
(169220000,207667200). The second endpoint's largest numerator bound is
3796785587436409323520000000000000 (112 bits), with denominator
1054243307520000000000000000. Numerator plus denominator is below 2^115,
including outward-division adjustment. All other scalar initialized formulas,
cover expressions, depth-cap tests, and cube tests have absolute bounds below
2^90; all ordinary parameter products are below 2^63.

Row polygons have normals among coordinate vectors and differences of two
coordinate vectors. Their nonzero 3x3 determinants with the row-sum normal
are +/-1,+/-2,+/-3; multiplying by6 represents every vertex exactly. Each
right side is bounded by3.1Q, so Cramer determinants, rejected candidate
coordinates, and membership sums stay below336Q<2^29. During a subsequently
rejected contraction pass, temporary depth coordinates stay within9DQ and
sums within30DQ. Candidate vertex tuples and the fail-closed node cap fit
ordinary counters.

## Continuous-domain acceptance

The closed depth boxes, minimum-index choices, and minimum-value intervals
cover all ties and boundaries. Row polygons are outward enlargements. Their
vertices are completely enumerated, including degenerate segments and points.
For every accepted mixed leaf, one fixed nonnegative candidate is checked on
all row-vertex tuples. Its polynomial is separately affine in complete rows
and affine in depths. The exact capped-simplex depth minimization therefore
extends every accepted leaf to all continuous points in it. The selected
raw matching defect sum is bounded above by the sum of all positive defects.
Resource exhaustion or an unresolved smallest cell returns failure.

The full-record audit checks source identity, exact parameters, complete root
coverage, successful return codes, per-log hashes, exact headers, one terminal
PASS per root, absence of failure diagnostics, and both tree accounting
identities. It is not a proof-assistant formalization or an independent second
implementation of every leaf inequality.
