#!/usr/bin/env python3
"""Build a manually curated, source-pinned dependency slice (not a kernel dump)."""
import csv
import hashlib
import json
import re
from pathlib import Path

import argparse
parser = argparse.ArgumentParser()
parser.add_argument('repository', type=Path)
parser.add_argument('--out', type=Path, required=True)
args = parser.parse_args()
ROOT = args.repository.resolve()
OUT = args.out.resolve()
OUT.mkdir(parents=True, exist_ok=True)
PREFIX = 'grh/Lean/grh/src/'
COMMIT = '161683ec208cf08df64e35d3e159e0d74dd7407f'
NODES = []

def node(id, name, module, cls, deps, finite, bounds, note='', relation='main-inequality ancestor'):
    path = PREFIX + module + '.lean'
    lines = (ROOT / path).read_text().splitlines()
    rx = re.compile(r'^\s*(?:(?:private|protected|noncomputable|unsafe)\s+)*(?:lemma|theorem|def|abbrev|structure)\s+' + re.escape(name) + r'(?=[\s:{(])')
    starts = [i for i, line in enumerate(lines) if rx.search(line)]
    if len(starts) != 1:
        raise ValueError((id, name, starts))
    start = starts[0]
    stop = start
    while stop + 1 < len(lines):
        if ':=' in lines[stop] or re.search(r'\bwhere\s*$', lines[stop]):
            break
        stop += 1
    header = '\n'.join(lines[start:stop+1])
    # Report the declaration head and its file's exact bytes; not inferred elaborated types.
    NODES.append(dict(id=id, name=name, path=path, line=start+1, header_end_line=stop+1,
        classification=cls, dependencies=deps, finite_consequence=finite,
        bound_status=bounds, representation_note=note, relation_to_main=relation,
        source_statement=header, file_sha256=hashlib.sha256((ROOT/path).read_bytes()).hexdigest(),
        url=f'https://github.com/VladimirReshetnikov/RH/blob/{COMMIT}/{path}#L{start+1}'))

def local_node(id, name, module, first, last, cls, deps, finite, bounds, note=''):
    path = PREFIX + module + '.lean'
    data = (ROOT/path).read_bytes()
    lines = data.decode().splitlines()
    NODES.append(dict(id=id, name=name, path=path, line=first, header_end_line=last,
        classification=cls, dependencies=deps, finite_consequence=finite,
        bound_status=bounds, representation_note=note,
        relation_to_main='local existential assertion in star_inequality',
        source_statement='\n'.join(lines[first-1:last]),
        file_sha256=hashlib.sha256(data).hexdigest(),
        url=f'https://github.com/VladimirReshetnikov/RH/blob/{COMMIT}/{path}#L{first}'))

node('R00','star_inequality','New/Reduction/MainInequality','iii',
 ['R01','R02','R03','R04','R05','R06','R07','R08'],
 'For the selected admissible parameter tuple, m*rem <= 11*L as stated. Constant ten follows either by retaining H>=9L in the unrounded codimension comparison, or by the documented sharpened lower-form allowance 2*b<=L with a rounding margin.',
 'Final comparison is bounded arithmetic; the production of Data, forms, twists and height witnesses is not an extracted primitive-recursive construction.',
 'The abstract real-valued theorem is not an iPRA judgment. Local arithmetic cancellation is separately proved in constant_ten.md.')
node('R01','enough_forms','New/Reduction/ShortAndEnough','iii',
 ['R11','R13','R28'],
 'Supply a finite selected translate set t and exact integer ranks s,v,r with 1<=r<=v, K*(v-r)<=v, and |t|*s*logDen<=3*v*logNum.',
 'Reference provides count 3*v*log b and codimension v/K, K=2*x1^2*b+1; explicit matrix codes and certified ranks are required.',
 'Only the bounded greedy rank sequence is needed, not IsSpread for every subspace.')
node('R02','span_short_integralRamified_eq_top','New/Reduction/ShortAndEnough','iii',
 ['R22','R23','R24','R25','R07'],
 'A finite spanning family of coded source columns with integrality certificates and squared-norm upper bound exp(H-m*rem+L+2G).',
 'Numerical norm exponent is explicit; coefficient-field presentations, exact spans, and finite local certificates are not supplied here.')
node('R03','indexLe_projectedPoincare','New/Reduction/ShortAndEnough','iii',
 ['R27','R41'],
 'For the selected finite family, aggregate local carrying matrices at a bounded prime list; the sum of logarithmic determinant losses is <= |t|*s*errorUnit.',
 'The factor |t|*s is explicit; IndexLe quantifies over all PrimePadicIso and does not itself bound witness matrices or prime support.')
node('R04','integral_forms_long','New/Determinant/Twist/LongForms','iii',
 ['R30','R31','R32','R33','R34','R42'],
 'With the same coded determinant, gain and index witnesses, v*(H-L-2b)+2*r*G<=c+2*delta; source publishes the weaker H-3L version.',
 'Completion cost <=v*b is explicit; bounded algebraic witnesses for height/product formula are missing.',
 'Strengthen to H-2L using 2b<=L; see constant_ten.md.')
node('R05','covolumeLe_of_normSqAt_le','New/Reduction/Lattices/TwistedLattice','i',
 [],
 'Finite Hadamard bound: for a coded Hermitian Gram matrix of r selected columns, det Gram <= product of certified squared column norms.',
 'Finite determinant expansion and rational norm intervals are sufficient; no unbounded search is needed once entries are supplied.',
 'Class i is the finite-matrix consequence. The source universally quantifies complex conjugates; the coefficient packet must enumerate the needed algebraic embeddings.')
local_node('R06','star_inequality: selected independent family','New/Reduction/MainInequality',101,109,'i',
 [],
 'Given an explicit finite list of translated short source columns, choose a maximal independent subfamily by bounded exact minor tests; its cardinality equals the rank of their span.',
 'Search over at most the supplied number of columns; exact minors are decidable in a supplied algebraic field.',
 'The proof calls the general theorem exists_fun_fin_finrank_span_eq on an arbitrary spanning set. A bounded finite list of short columns is an extra representation obligation.')
node('R07','eventually_gainBudget_le','New/Reduction/ShortAndEnough','ii',
 ['R43','R44'],
 'For every M>=1+max(ceil(x1),N), G<=sum_{p<M,prime} floor(gain_p-allowedLoss_p)*log p.',
 'Gain support is explicitly smallNonsplitPrimes union {N}. Replace the proof\'s finite-set bound by the displayed bound; finite logs have elementary rational interval approximations.',
 'This eventual statement is harmless after finite support is used; it is not the same issue as unbounded height-prime support.')
node('R08','mainAmount_nonneg','New/Reduction/PrimeSums','ii',
 [],
 'The signed rational encoding H has a certified nonnegative value, using the stronger reference lower bound x^4*f*a<=mainAmount.',
 'Finite prime sums and explicit size inequalities suffice after period/log constants have names; those names are not constructed by this lemma.')
node('R09','Data.signed_primeRemainder_bound','New/Reduction/OneSidedBound','i',
 ['R10','R00'],
 'For positive m,a,u and c=|aPlaces|, u=|bPlaces|, clear denominators in m*(R_q(x)-R_q(x1)+(c/u)*R_1(x1))<=C*phi(q)*(c/u)*logB^4.',
 'A finite rational ring identity once both sides are the same named remainders; source takes arbitrary C.',
 'The concrete numerator equality with leftAmount/rightAmount requires a separate exact coding bridge, not identification by notation.',
 relation='downstream conversion in OneSidedBound, not an ancestor of star_inequality')
node('R10','totalRemainder_eq','New/Reduction/PrimeSums','ii',
 [],
 'rem=a*(u*(R_q(x)-R_q(x1))+c*R_1(x1)); after denominator clearing this is a finite equality of signed natural numerators.',
 'Prime sums have explicit finite cutoff. Equality of the analytic centering constants with the existing PRA names must be supplied.',
 'The class is finite sum/logarithmic bookkeeping conditional on the name bridges.')
node('R11','isSpread_goodPoincare','New/Spanning/SecondMoment/SpanningTheorem','iii',
 ['R12','R14','R15'],
 'At each generated greedy stage, provide a translate s_j and the exact preimage rank q_j; after source restriction: 32*K*v*q_j <= (16*K*(v+r_j)+3*v)*sourceRank.',
 'The numerical error 3/(16*b^2) is explicit; exact Poincare matrices, ranks and the necessary approximation separation are not constructed.',
 'The universal statement over all complex subspaces is stronger than the finite sequence needed downstream.')
node('R12','isSpread_of_second_moment','New/Spanning/SecondMoment/FewTranslates','i',
 [],
 'For finite exact matrices of a unitary group action, a commuting self-adjoint projector P, a near-isometry certificate and a second-moment certificate, bounded search over the group finds a translate with the specified preimage-rank bound.',
 'Finite sums, Cauchy-Schwarz, rank-nullity and a finite average are the operative proof; exact input/rank certificates are still needed.',
 'Do not infer exact rank from numerical approximations without a determinant separation bound.')
node('R13','IsSpread.exists_few_le_finrank_iSup_range','New/Spanning/SecondMoment/FewTranslates','ii',
 [],
 'Greedy iteration for at most ceil(log(K)/rate), rate=2*sourceRank/(5*v), yields missing rank<=v/K and count*sourceRank <=(5/2)*(1+log K)*v.',
 'An explicit rate and stopping formula are in the source; rational upper logarithm bounds or the existing SpreadDecayLog format remove real ceilings.',
 'Only rank-sequence premises at the generated stages are needed.')
node('R14','isNearIsometry_e₀_comp_scaledPoincare','New/Spanning/SecondMoment/SpanningTheorem','iii',
 ['R18','R17','R20'],
 'For each required preimage subspace U, the coded Gram quadratic form of e0*P on U has Hilbert-Schmidt square >=rank(U)-5*b^-4*sourceDim.',
 'Explicit final error 5*b^-4; no finite truncation modulus for constructing P is provided at this interface.')
node('R15','targetDim_mul_sum_hilbertSchmidtNorm_sq_le','New/Spanning/SecondMoment/SpanningTheorem','iii',
 ['R16','R19'],
 'v*sum_{g in G} ||P^*rho(g)P||_HS^2 <= |G|*(1+9/b^4)*sourceDim^2.',
 'The numerical second-moment error is explicit; producing the coefficient and moment certificates remains an analytic/automorphic extraction problem.')
node('R16','targetDim_le_card_mul_besselDegree_mul_mass','New/Spanning/SecondMoment/SpanningTheorem','iii',
 [],
 'A coded target basis and dimension bound v<=|G|*degree*mass; its product with the moment bound cancels degree*mass.',
 'The source uses equality of multiplicities between indefinite and definite spaces and a mass formula; finite basis enumeration and exact rank certification are absent here.')
node('R17','hasAmplitudeBlocks_scaledPoincare','New/Spanning/SecondMoment/SpanningTheorem','iii',
 ['R21','R45'],
 'For the finite selected group elements and source coordinates, a certified approximation to P^*rho(g)P equals a finite truncation of the amplitude sum within an explicitly budgeted error.',
 'The reference gives an exact infinite-sum/integral identity; a primitive-recursive truncation schedule and error transport are required.',
 'An explicit final moment bound does not by itself supply a computable modulus for this identity.')
node('R18','bad_types_rare','New/Spanning/SecondMoment/SpanningTheorem','i',
 [],
 'Finite group-algebra matrices e_0,e_1 are central idempotents, their tensor gives the chosen projector, and Re((1-e_i)[1])<=b^-8/2.',
 'Finite group/character tables and degree/count inequalities are bounded once fields and character values are explicitly coded.',
 'An algebraic-field code for character values is necessary; no infinite Galois representation is needed for this finite group calculation.')
node('R19','sum_hilbertSchmidtNorm_scaledPoincare_sq_le','New/Spanning/SecondMoment/SpanningTheorem','iii',
 ['R17','R46'],
 'The finite moment sum has upper bound (1+9/b^4)*mainSecondMoment.',
 'Explicit final error; amplitude sums still arise from infinite analytic objects.')
node('R20','HasAmplitudeBlocks.isNearIsometry_piTensorElem_comp','New/Spanning/Unfolding/Moments','iii',
 ['R17','R18'],
 'From finite amplitude certificates, certify ||P^*P-I||_HS^2 and bad-projector mass, then deduce a lower Gram bound with error5*b^-4.',
 'Final constants are explicit; finite matrices and residual bounds for the amplitude input are required.')
node('R21','poincare_eq_poincareMap_comp','New/Spanning/Unfolding/SeriesPeriod','iii',
 [],
 'An exact finite normalization or a controlled approximation identifies the source-coordinate map used in spread with the map used in the seesaw identity.',
 'Definitions besselPoint and besselForm use chosen witnesses of an existence theorem. No bounded algebraic presentation of the common normalization is supplied.')
node('R22','span_isShort_ramifiedSourceForms_eq_top','New/UpperBound/Size/ShortColumns','iii',
 ['R28'],
 'A finite coded source basis whose ramifying images span the ramified source, with integral coefficients and squared conjugate norms <=exp(errorUnit).',
 'There are explicit short-basis and class-count bounds; extraction of bounded lists of classes/coordinates and all required exact field certificates remains necessary.')
node('R23','seesaw_identity','New/UpperBound/Seesaw/SeesawIdentity','iii',
 [],
 'For each needed finite twist and selected source column, one common nonzero normalization c identifies the lower lift with a coded admissible finite upper-chain combination.',
 'The source gives finitely supported chain data and explicit combination-size bounds, but obtains the equality from adelic integrals/unfolding and arbitrary complex normalizations.',
 'A finite matrix identity may replace it; defining such matrices and proving this identity is an open input, not an already extracted theorem.')
node('R24','weylNormSq_compositeLift_le','New/UpperBound/Size/ArchimedeanSize','iii',
 [],
 'At selected columns, a rational norm upper certificate has exponent B+H-m*rem+2*sum gain_p log p+errorUnit.',
 'All final exponents are explicit; jet coefficients/period normalizations and algebraicity need bounded codes and analytic error budgets.')
node('R25','normSqAt_goodProjTranslate_le','New/UpperBound/Size/ArchimedeanSize','ii',
 [],
 'Finite good projection increases the logarithmic squared norm by at most x^99.',
 'Uses finite group order and class-count upper bounds; once finite coefficient/conjugate data are supplied, elementary rational log intervals suffice.',
 'The finite sum estimate itself has explicit loss; this is separate from constructing the source forms.')
node('R26','exists_colengthDvd_gaugeLe_compositeLift','New/UpperBound/Divisibility/LocalDivisibility','iii',
 [],
 'For each relevant prime p, explicit integral carrying matrices have determinant valuation j<=allowedLoss_p*sourceDim/2 and make selected lifted columns divisible by gain_p-allowedLoss_p.',
 'Four cases (split/large, nonsplit nonexceptional, exceptional, and p=N) are explicit. CM/local-field coefficient realization and bounded carrying matrices remain necessary.',
 'Large/split primes have zero gain/loss; a finite support proof is available for gain, not automatically for the final global height multiplier.')
node('R27','indexLe_of_mem_image_projectedPoincare','New/Reduction/ShortAndEnough','iii',
 ['R26','R28','R29','R41','R43'],
 'One selected translate costs at most sourceRank*errorUnit in the finite prime-sum index certificate.',
 'The factor-two comparison of source and ramified-source dimensions is explicit; local witnesses are not uniformly bounded here.')
node('R28','finrank_sourceForm_le_two_mul','New/Reduction/ShortAndEnough','i',
 [],
 'Given coded ramifying operators and their nullity bounds, sourceDim<=2*ramifiedSourceDim.',
 'Finite rank-nullity and the explicit guard f/(N-1)<=1/2.',
 'Requires exact finite matrix presentation, not real numerical rank estimation.')
node('R29','projectedPoincare_mem_integralVectors','New/Reduction/ShortAndEnough','iii',
 ['R23'],
 'For each selected local prime/twist certificate, the scaled projected source columns satisfy the target integrality congruences.',
 'Seesaw equality and floor of gain-loss provide the formal implication; no new uniform bound on the input local witnesses.')
node('R30','covolume_add_index_nonneg','New/Reduction/Lattices/TwistedLattice','iii',
 ['R05','R37'],
 'For a common nonzero coded full Gram determinant, its upper archimedean bound plus twice local index loss minus twice gained divisibility plus completion and ratio-height costs is nonnegative.',
 'Finite determinant identities are explicit; the height input still quantifies over all prime-adic embeddings and arbitrary complex multipliers.')
node('R31','exists_span_isAuxiliaryForm_eq_top','New/Determinant/Twist/LongForms','iii',
 ['R38'],
 'Supply at most v auxiliary columns completing the selected family, with squared-norm cost2*x1^2*b^2 and denominator-height cost b per completed column.',
 'The source bounds costs, but gives an unbounded spanning set and a normalization function over all twists.')
node('R32','New.exists_isRegularFamily','New/Congruences/FitTwistsExist','iii',
 ['R40'],
 'For a finite relevant-prime list and its algebraic embeddings, provide one coded twist per local condition and bounded determinant-denominator certificates.',
 'The source uses choice over PrimePadicIso and Selmer/Galois twist existence; no primitive-recursive modulus/conductor bound is given here.',
 'A finite list of twists suffices only after relevant-prime and coefficient-field bounds are justified.')
node('R33','heightLe_liftDeterminant_ratio','New/OneLift/LiftVolumeHeight','iii',
 ['R39','R32'],
 'For each lift j<=m and each relevant prime, a finite determinant ratio has a certified logarithmic height <=v*k*(logB*denominatorBudget-directionAmount).',
 'Uses comparison operators and denominator bounds; the nonzero determinant numerator, coefficient field and all prime supports need effective codes.')
node('R34','heightLe_chainDeterminant_one_div','New/Determinant/Twist/LongForms','iii',
 ['R33','R35'],
 'Multiply the m finite determinant-ratio certificates plus their common scalar certificate to obtain height <=v*(b+L-H).',
 'The finite multiplication step is explicit; the source height witnesses remain arbitrary complex numbers/functions.')
node('R35','exists_chainDeterminant_eq_norm_pow_mul_prod','New/Determinant/Chain/NormOfChain','iii',
 [],
 'At finitely many used twists, exact determinant-factorization identities relate the chain determinant to the product of the single-lift determinants and a bounded common scalar.',
 'The reference supplies a height bound for the scalar but not an explicit algebraic coefficient presentation or primitive-recursive degree/height bound.')
node('R36','log_product_formula','New/Reduction/Lattices/Heights','ii',
 [],
 'For nonzero a/b in Q and M>max(|a|,b), the finite prime valuation sum cancels log|a/b|.',
 'Fully finite factorization with explicit prime cutoff; logarithms admit explicit rational intervals. Can instead use the equivalent exact multiplicative identity.')
node('R37','nonneg_of_one','New/Reduction/Lattices/Heights','iii',
 ['R36','R47'],
 'For an explicitly presented nonzero algebraic multiplier, finite conjugate norm bounds and a complete finite prime-factor/valuation certificate imply nonnegative total logarithmic budget.',
 'The source first proves an unspecified complex H algebraic from bounds under every C~Qpbar isomorphism, then chooses M=N0+|Norm(H).num|+Norm(H).den+1. Neither degree nor norm cutoff is bounded by the selected input.')
node('R38','exists_span_short_lifts_eq_top','New/Determinant/AuxiliaryForms/SpanningForms','iii',
 [],
 'A finite list of auxiliary target generators and finitely many twist-normalization values have certified integrality and short-norm bounds.',
 'The source provides numerical norm/denominator costs but uses adelic forms, periods and chosen normalizations; a finite list with exact coefficient bounds is not supplied.')
node('R39','isComparisonOperator_comparisonOp','New/OneLift/LiftVolumeHeight','iii',
 [],
 'At the selected lifts and twists, finite comparison matrices satisfy the same pairing identity, false-lift annihilation, local integrality, and norm bound.',
 'The source bounds operator norms but constructs the operator through analytic/theta objects and orthogonal projection; exact coded entries and rank separation are required.')
node('R40','New.Selmer.exists_mFoldTwist_hasDenominatorsLe','New/Congruences/FitTwistsExist','iii',
 [],
 'For finitely many eigensystems/lifts at one prime, one coded twist satisfies all denominator and local ratio constraints simultaneously.',
 'Finite number of eigensystems is established abstractly; no explicit enumeration bounds, bounded finite quotient for Galois data, or effective auxiliary prime search is supplied.')
node('R41','indexLe_of_colengthDvd','New/Reduction/Lattices/TwistedLattice','i',
 [],
 'Finite carrying matrices with determinant divisibility imply the corresponding finite signed logarithmic index inequalities.',
 'Finite minors and determinant expansion suffice for supplied coefficient/local data.',
 'Its full source statement uses all prime-adic embeddings; class i refers only to the bounded matrix-certificate inference and does not manufacture those embeddings or witnesses.')
node('R42','exists_extend_basis_of_span_eq_top','Lib/General/LinearAlgebra/GramDeterminant','i',
 [],
 'Complete the selected independent columns with columns from the supplied finite auxiliary spanning list.',
 'At most v-r columns; bounded search among the supplied list with exact rank certificates.',
 'This completes an already chosen independent family; R06 instead selects an independent subfamily from the translated short family.')
node('R43','sum_allowedLoss_mul_log_le','New/UpperBound/Size/Estimates','ii',
 [],
 'For a finite list of primes, sum allowedLoss_p*log p<=errorUnit.',
 'The summands and numerical budget are explicit; finite logarithm and prime-sum estimates must be recoded, with no limit object required for the displayed finite consequence.')
node('R44','sum_log_smallNonsplitPrimes_union_le','New/Reduction/ShortAndEnough','ii',
 [],
 'Sum of log p over p<x1 nonsplit or p=N is <=b.',
 'Finite set, elementary estimate ceil(x1)*x1+log N<=b; explicit rational log intervals suffice.')
node('R45','petersson_poincare','New/Spanning/Unfolding/PoincareSeries','iii',
 [],
 'At the finite selected coordinate pairs, replace the Petersson product by a finite amplitude sum with a certified rational error.',
 'Exact integral/infinite-series unfolding is proved; the entrywise approximation modulus needed by PRA is not part of this theorem.')
node('R46','sum_secondMoment_le','New/Spanning/Unfolding/MomentBounds','iii',
 [],
 'A finite positive-type kernel on the chosen finite group, with certified block estimates, satisfies total second moment <=(1+9/b^4)*mainSecondMoment.',
 'The finite maximization step can be bounded; the amplitude kernel entries come from infinite sums and require quantitative finite replacement.',
 'Finite.exists_max itself is not an essential non-effective obstruction once exact coded comparison data are given.')
node('R47','New.isAlgebraic_of_norm_complexToCp_le','Lib/General/NumberTheory/PadicLimitsValuation','iii',
 [],
 'Avoid this global theorem by supplying a defining polynomial, a nonzero algebraic coordinate, its finite conjugate list and degree/height bounds for every multiplier used.',
 'The theorem only proves algebraicity from all isomorphisms; it supplies no polynomial, degree, or coefficient-height bound.',
 'This is a concrete obstruction to mechanically extracting a bounded product-formula certificate; it is not a proof of unprovability in PRA.')

metadata = dict(
    commit=COMMIT,
    scope='Curated source-statement slice for the main determinant comparison; not a kernel dependency extraction and not a complete transitive theorem graph.',
    edge_semantics='Dependencies record the principal directly used mathematical inputs or the next explicitly named factor in the proof, omitting routine ring/order/cast/library lemmas. Full exact headers are source text, not elaborated Lean types.',
    classification_semantics=(
        'i = the displayed bounded finite arithmetic/linear-algebra consequence once its coefficient packet is supplied; '
        'ii = an explicitly bounded elementary analytic consequence with a rational interval route; '
        'iii = witness/normalization/global analytic production needing an additional finite presentation or bound. '
        'A source theorem with arbitrary complex or adelic operands is not claimed literally to be a PRA formula. '
        'representation_note and finite_consequence record the required replacement. '
        'No classification proves PRA-provability, impossibility, or primitive-recursive witness extraction.'),
    constructive_log_rate=(
        'For integer a>=1 and precision p, let M=(a-1)*2^p. '
        'L_p=sum_{j=1}^M 1/(2^p+j), U_p=sum_{j=0}^{M-1}1/(2^p+j). '
        'Monotone Riemann sums give L_p<=log a<=U_p and U_p-L_p=(1-1/a)*2^-p<=2^-p. '
        'These are finite primitive-recursive rational sums; this observation does not supply rates for the automorphic integrals.'),
    node_count=len(NODES), nodes=NODES)
ids = {x['id'] for x in NODES}
assert all(set(x['dependencies']) <= ids for x in NODES)
(OUT / 'curated_core_graph.json').write_text(json.dumps(metadata, ensure_ascii=False, indent=2)+'\n')
fields = ['id','name','path','line','classification','dependencies','finite_consequence','bound_status','representation_note','relation_to_main','url']
with (OUT / 'curated_core_graph.csv').open('w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    for n in NODES:
        row = {k:n[k] for k in fields}
        row['dependencies'] = ';'.join(row['dependencies'])
        w.writerow(row)

md = ['# Source statements in the curated core graph', '', f'Commit: `{COMMIT}`.', '', metadata['scope'], '', metadata['classification_semantics'], '']
for n in NODES:
    md += [f"## {n['id']}: `{n['name']}`", '',
        f"Source: [{n['path']}:{n['line']}]({n['url']}). Class **({n['classification']})**.", '',
        '```lean', n['source_statement'], '```', '',
        f"Principal dependencies: {', '.join(n['dependencies']) or 'finite/local inputs described below'}.", '',
        '**Finite consequence.** '+n['finite_consequence'], '',
        '**Bounds.** '+n['bound_status'], '']
    if n['representation_note']:
        md += ['**Qualification.** '+n['representation_note'], '']
(OUT/'core_statement_signatures.md').write_text('\n'.join(md)+'\n')

dot = ['digraph main_inequality_core {', '  rankdir=TB;', '  node [shape=box];']
colors={'i':'#d8ead3','ii':'#fff2cc','iii':'#f4cccc'}
for n in NODES:
    label=(n['id']+'\\n'+n['name']+'\\n('+n['classification']+')').replace('"','\\"')
    dot.append(f'  {n["id"]} [label="{label}",style=filled,fillcolor="{colors[n["classification"]]}"];')
    for dep in n['dependencies']:
        dot.append(f'  {dep} -> {n["id"]};')
dot.append('}')
(OUT/'curated_core_graph.dot').write_text('\n'.join(dot)+'\n')
print(json.dumps({'nodes':len(NODES),'counts':{c:sum(n['classification']==c for n in NODES) for c in colors},'outputs':['curated_core_graph.json','curated_core_graph.csv','core_statement_signatures.md','curated_core_graph.dot']}, indent=2))
