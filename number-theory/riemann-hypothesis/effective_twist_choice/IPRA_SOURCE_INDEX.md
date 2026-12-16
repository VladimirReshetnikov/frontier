# Pinned iPRA source index

Repository: `VladimirReshetnikov/RH`.

Commit: `161683ec208cf08df64e35d3e159e0d74dd7407f`.

These are source-audit references, not an independent build or a claim that the proposed effective twist theorem is formalized. All line numbers refer to this commit. For source paths below, prefix

`pra/Derivations/Lean/IPRADerivations/`.

The pinned source root is [IPRADerivations at the audited commit](https://github.com/VladimirReshetnikov/RH/tree/161683ec208cf08df64e35d3e159e0d74dd7407f/pra/Derivations/Lean/IPRADerivations).

## Consumer rows and exact arithmetic

| Source path after the prefix | Lines | Relevant contract |
|---|---:|---|
| `AnalyticNumberTheory/GRH/Completion/SegmentPositivityTwisted.lean` | 110–122 | `twistRow` is a modulus lower bound 1/B and derivative cap M; `twistRows` includes `o < succ (count q)`, including the original principal slot's twist. |
| Same source | 129–143 | `twisted_bound_rows` derives the uniform twisted root-sum bound without a root-count factor. |
| Same source | 176–199 | `twistStage` additionally contains a root-sum comparison; `twistSchema` quantifies over the continuation mesh. Twist choice alone supplies the row component. |
| Same source | 242–286 | `bound_schema_of_twist` and `real_segment_margin_twist` consume these conditional schemas. |
| `AnalyticNumberTheory/GRH/Completion/VerticalCentreBound.lean` | 98–154 | `centre_two_sided`; the hypothesis `twisted` at line 141 bounds the twisted root sum. |
| `Analysis/RationalArithmetic/OrderBounds/GaussianRationalLowerBounds.lean` | 29–54 | `lower`, `lower_from_representation`, `lower_to_cleared`: lower modulus A/B is the cleared inequality A²E² ≤ B² normSq(u). |
| `Analysis/RationalArithmetic/Distances/GaussianRationalMetric.lean` | 42; 212–246 | Upper modulus comparison, primitive recursive checker, Booleanity, reflection, and the cleared equivalence. |
| `Analysis/RationalArithmetic/OrderBounds/GaussianRationalLowerWithError.lean` | 32–39 | `lower_after_error`: exact rational transfer of a margin through an error bound. |

## Tables, stages, and standard interpretation

| Source path after the prefix | Lines | Relevant contract |
|---|---:|---|
| `AnalyticNumberTheory/GRH/Completion/FarRightSums.lean` | 104–111 | `ownTable` uses the scheduled source at stage k+1; `ownRoots` uses the split root list at k. |
| `AnalyticNumberTheory/GRH/Evaluators/Nonprincipal/Taylor/NonprincipalExponentTaylorTable.lean` | 67–85; 112–137 | Scheduled stored table; standard reading at physical variable s=z+anchor J; ordinary analytic approximation error. The latter is not a PRA judgment. |
| `AnalyticNumberTheory/GRH/Evaluators/Shared/RetainedTaylorEvaluationReading.lean` | 32–57 | `query`, `read_name_sample`, `name_LFunction_error`: the interpretation is the ordinary uncompleted Dirichlet L-function. |
| `AnalyticNumberTheory/GRH/Evaluators/Shared/RetainedTaylorEvaluationName.lean` | 39–50; 94–108 | Source guard, clock r+543, sampled schedule, and object-level later-stage distance at most 2^(-r). |
| `AnalyticNumberTheory/GRH/Evaluators/Shared/RetainedTaylorOuterBound.lean` | 179–198 | Proven outer coefficient bound and unconditional scheduled degree refinement under the source hypotheses. |

## Stage-independent caps

| Source path after the prefix | Lines | Relevant contract |
|---|---:|---|
| `AnalyticNumberTheory/GRH/Evaluators/Quartic/Taylor/QuarticTaylorCoefficientProgram.lean` | 27–28 | `anchor J = 1024 (J+12)²`. |
| `AnalyticNumberTheory/GRH/Evaluators/Shared/RetainedTaylorDegreeBudget.lean` | 23–32 | Inner numerator 128A−2, outer numerator R=128A−1, magnitude 2048(q+1)(A+1)². |
| `AnalyticNumberTheory/GRH/Evaluators/Shared/RetainedTaylorUniformDerivativeBound.lean` | 38; 66–95 | Derivative cap M(q,J)=2048(q+1)(A+1)²R², valid uniformly in the schedule and split stage on the guarded inner disk. |
| `AnalyticNumberTheory/GRH/Evaluators/Shared/RetainedTaylorValueLipschitz.lean` | 32–77 | Lipschitz cap L(q,J)=M(q,J)(R+1) and exact same-stage finite-Horner distance transfer. |

The stage shift gives the useful adapter: certificate split stage `kc=r+542` is sample r; every later `ownTable` stage at least kc is within 2^(-r), under the source guard. With r at least 8 and 2^r at least 4B, this supplies a loss at most 1/(4B). A certificate net of cover radius at most 1/(4B L(qD,J)) supplies a second loss at most 1/(4B). A tested margin 2/B therefore leaves more than the required 1/B at every later query covered by these guards. This paragraph is a proposed composition of existing interfaces; the complete adapter has not been added to the repository.

## Status and missing existence input

| Repository source | Lines or search key | Audit finding |
|---|---|---|
| `pra/Derivations/Lean/IPRADerivations/AnalyticNumberTheory/GRH/Characters/Arithmetic/TwistCertifiedLower.lean` | 113 onward | Conditional certificate lower bound for the principal-twisted real evaluator. It does not choose d or prove a passing all-character box certificate exists. |
| `pra/Derivations/GRH-CLAIMS.md` | Search `GRH/Completion/SegmentPositivityTwisted`, `VerticalCentreBound`, `KappaLinkStages`, `PrimeWindowSupplyCofinal`; also `TwistCertifiedLower` | Status ledger distinguishes the checked conditional continuation/evaluator statements from missing analytic inputs. |
| `pra/docs/reports/grh_ipra_proof/sections/zero_exclusion.tex` | 53–80 | Paper blueprint for effective twist choice: finite Gaussian/strip work, Legendre Gram and shell moment, and prime supply. |
| Same report source | 90–101 | Lists effective good-twist formalization as open. The involution-class shortcut is specialized and does not by itself cover arbitrary reduced d0 modulo q0. |

The audit found arithmetic twist encodings, finite evaluators, exact rational checks, and the transport estimates above. It did not find a formalized family zero-density or quadratic large-sieve/moment theorem proving a bounded prime search succeeds. Existing upper bounds for progression primes and conditional prime-supply modules are not such a derivation. The hard missing statement is the finite existence of a passing prime; implementing the selector does not discharge it.
