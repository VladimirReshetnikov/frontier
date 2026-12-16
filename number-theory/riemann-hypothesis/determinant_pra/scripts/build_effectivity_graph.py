"""Extract source-anchored nodes for the non-effective branch audit.

No Lean elaboration, import-closure proof extraction, or proof validation is
performed. Edges below are manually audited, with their strength recorded.
"""
from pathlib import Path
import csv
import json
import re

import argparse
parser = argparse.ArgumentParser()
parser.add_argument('repository', type=Path)
parser.add_argument('--out', type=Path, required=True)
args = parser.parse_args()
HERE = args.out.resolve()
HERE.mkdir(parents=True, exist_ok=True)
REPO = args.repository.resolve()
SRC = REPO / 'grh/Lean/grh/src'
COMMIT = '161683ec208cf08df64e35d3e159e0d74dd7407f'

# id, path, exact declaration token, source class, finite replacement, blocker
rows = [
('E01','New/UpperBound/Seesaw/IntegralAsCosetSum.lean','_root_.New.Grading.exists_integral_eq_sum_over_cut','iii',
 'Equality of explicitly bounded finite coset sums, with marked normalization scalar.',
 'Proof chooses a measurable cutoff for a proper action and defines a scalar by an integral; no rational rate or scalar field/height packet is returned.'),
('E02','New/UpperBound/Seesaw/SeesawIdentity.lean','seesaw_identity','iii',
 'For each needed twist and each selected source column, a finite exact matrix identity lower = c times upper, with support, integrality and size certificates.',
 'A complex unit c and finitely supported coefficient family are selected; source does not bound algebraic degrees/heights of a packet realizing the entries.'),
('E03','Lib/CM/FormalGroup/FormalParameter.lean','exists_scaled_formalParam','iii',
 'Truncated polynomial congruences Y-Y^q=X mod pi through degree J, together with the marked source-parameter substitution.',
 'Uses a completed algebraically closed field and a whole power series. A bound for the common coefficient field and a source-identification proof are needed.'),
('E04','New/Derivatives/FormalGroup/FrobeniusCongruence.lean','exists_negLogTheta_frobenius_congruence','iii',
 'Coefficient equations q*g_n-pi^n*g_n=pi*H_n for n<J after denominators are cleared in a finite residue ring.',
 'Membership in the integral series ring and the relation to the original CM theta jet are not merely ring-table axioms.'),
('E05','New/Derivatives/Vacuum/Divisibility.lean','exists_hasNormalForm_jetSeries','iii',
 'Finite normal-form coefficient identity at degree <J; only (e,j) with (p^e+1)*p^j<J enter.',
 'The witnesses varpi,l,W live over O_Cp. A marked finite coefficient packet for the actual source jet remains necessary.'),
('E06','New/Derivatives/Vacuum/Divisibility.lean','norm_jet_minorProd_jetSeries_le','iii',
 'A divisibility certificate in O_L/(p^h) for the explicitly coded finite minor-product derivative, with enough precision for the asserted lower valuation.',
 'The finite shadow is arithmetic, but the source statement is about original analytic CM jets and completed-field coefficients.'),
('E07','Lib/GaloisRep/Main/OddRank.lean','New.GaloisRep.sphericalCompat_of_odd','iii',
 'Bounded finite-quotient representation/pseudorepresentation tables attached to the actual finite Hecke data and required local conditions.',
 'Builds representations over quadratic steps for every T and glues open-subgroup representations; no effective stage or quotient-size bound is returned.'),
('E08','Lib/GaloisRep/Main/AllRanks.lean','New.GaloisRep.sphericalCompat_std','iii',
 'Finite compatible representations with Hecke polynomial identities at the finite Frobenius classes consumed downstream.',
 'Uses attached representations and density of most Frobenii. Arbitrary finite representation tables do not establish attachment to the actual Hecke data.'),
('E09','New/Congruences/GaloisRepresentations/RowsFromEigensystems.lean','exists_isMainSummand_descentPair','iii',
 'For every selected finite eigensystem, finite main-summand matrices, reduction/semisimplification certificates, and the required local relation tables.',
 'Obtains an attached representation from sphericalCompat_std. Coefficient-ring, finite quotient and local-condition bounds are not supplied.'),
('E10','New/Congruences/Selmer/OneSystem.lean','finite_selmerModule','iii',
 'A finite common quotient containing every cocycle under consideration, plus exact finite linear conditions.',
 'Finiteness of continuous cocycles unramified outside S is used without a numerical common-quotient bound. Conditional bounds are given in the audit.'),
('E11','New/Congruences/Selmer/OneSystem.lean','exists_openNormalSubgroup_forall_eq_zero','iii',
 'An explicit finite quotient on which all relevant bounded-coefficient cocycles factor.',
 'An open normal subgroup is obtained from a finite set of continuous homomorphisms, with no index or coding bound.'),
('E12','New/Congruences/Selmer/OneSystem.lean','exists_matrix_selmerAtPoint_equiv','iii',
 'A bounded finite matrix over a marked finite coefficient ring, whose kernel is the finite Selmer system.',
 'Columns are existentially finite and rows are an arbitrary type; complete relation-row enumeration is not bounded.'),
('E13','New/Congruences/Selmer/AuxiliaryPrimes.lean','New.Selmer.exists_isAuxPrimeDataAt','iii',
 'A bounded prime with a prescribed finite Frobenius conjugacy class, together with finite ray-class character and auxiliary-prime certificates.',
 'Uses S-unit generators, roots, an open subgroup, and qualitative Chebotarev; no prime norm bound is returned.'),
('E14','New/Congruences/Selmer/Line.lean','exists_twistPolynomials','iii',
 'Explicit s0, coefficient system and polynomial degrees/heights; for N at least max(M+1,ceil(M/r),ceil(Mprime/r)), the displayed finite certificate exists.',
 's0=2*c*(1+s), but the descent bound s and finite system are unbounded existentials; the final eventual-in-N arithmetic is easy once supplied.'),
('E15','New/Congruences/Selmer/RootsOfUnity.lean','exists_lt_mul_sum_radiusExponents','iii',
 'For rational B,delta,rho>0, H=(1+ceil(1/rho))*2^(1+floor(2*B/delta)) gives delta times the finite harmonic sum >B.',
 'Source invokes divergence of the harmonic series; the audit gives an elementary explicit replacement, so this node can be removed from the genuinely open list.'),
('E16','New/Congruences/Selmer/RootsOfUnity.lean','exists_rootsOfUnity_ellVal_eval_le_add','iii',
 'Use delta=min(epsilon,1)/(s0+2), B=beta+1 and the E15 bound; search roots of order dividing p^H in a common cyclotomic extension.',
 'The exponent bound is explicit. A bounded coefficient field and finite valuation/evaluation packet for the input polynomials are separate requirements.'),
('E17','New/Congruences/Selmer/GeneralTheorem.lean','exists_anticyclotomic_twist','iii',
 'A bounded finite set of auxiliary primes and finite character tables satisfying the displayed small-twist inequalities for j<=m.',
 'Still depends on finite-system/descent/auxiliary-prime bounds, despite the explicit root-of-unity exponent replacement.'),
('E18','New/Congruences/Selmer/TwistingTheorem.lean','exists_mFoldTwist_hasDivisibleSelmerLengthLe','iii',
 'For each required j and summand, one finite matrix kernel count bounds normalized length; finite critical-pair valuation certificates accompany it.',
 'Requires actual attached main summands, complete crystalline local relations, and marked finite coefficient fields.'),
('E19','New/Congruences/LocalLoss/Basic.lean','crysRelations','iii',
 'An explicit finite row list over O/(p^h), with completeness against the crystalline relations actually used, or a proved safe larger kernel.',
 'Relations are defined as all linear relations on crystalline cocycles of local decomposition groups; bounded rank alone does not give a computable row list.'),
('E20','New/Congruences/LocalLoss/CrystallineCocycles.lean','New.Selmer.normLength_dualDefect_le_of_crystallineSizes','iii',
 'Finite local matrices A,B with inclusion certificates and a cardinality/index inequality corresponding to normalized dual defect <= index*y.',
 'The source uses crystalline lattices, completion groups and Kummer charts. A finite local-model theorem with complete relations is still needed.'),
('E21','New/Congruences/FirstOrder/DenominatorBound.lean','exists_operator_det_clearingBound','iii',
 'A matrix Lambda in a marked common coefficient packet, with determinant valuation bound and integral-image/pairing checks on bounded spanning columns.',
 'The finite determinant consequence is clear, but the operator is constructed from the preceding Selmer/local comparison machinery and infinite Hecke data.'),
('E22','New/Congruences/FirstOrder/DenominatorBound.lean','denominatorLe_clearingBound','iii',
 'The finite Lambda certificate E21, in the interface needed by the selected good-lift matrices.',
 'DenominatorLe quantifies over all integral forms and all p-adic embeddings; a finite spanning/basis packet must justify the restriction.'),
('E23','New/Congruences/FitTwistsExist.lean','New.Selmer.exists_mFoldTwist_hasDenominatorsLe','iii',
 'A bounded twist certificate with all finite good-lift and main-pair denominator certificates at one marked prime/embedding.',
 'The set of all nonzero Hecke eigensystems is finite but chosen as a set of infinite functions; an effective finite Hecke algebra presentation is missing at this interface.'),
('E24','New/Congruences/FitTwistsExist.lean','New.exists_isRegularFamily','iii',
 'A finite list of necessary prime/embedding certificates together with a uniform omitted-prime estimate, or a fixed algebraic-scalar product-formula certificate.',
 'Choice is over every prime and every C-to-Qpbar isomorphism. Finiteness of a single scalar packet does not itself bound a family depending on the prime.'),
('E25','New/OneLift/LiftVolumeHeight.lean','heightLe_liftDeterminant_ratio','iii',
 'A rationally rounded finite height/product-formula inequality for the selected determinant ratio, backed by a marked common algebraic packet.',
 'Uses all complex automorphisms and all p-adic isomorphisms through HeightLe; the parent core audit treats the subsequent algebraicity gate.'),
]

supplementary = [
('S01','New/Derivatives/FormalGroup/FiniteNormalizedJet.lean','exists_normalizedSourceJet_polynomial','iii',
 'Finite polynomial equality below degree J with a marked, degree-bounded coefficient packet.',
 'Finite support does not bound the degree or code size of the O_Cp coefficients or the resolution data.'),
('S02','New/Derivatives/FormalGroup/FiniteNormalizedJetResidue.lean','exists_integral_prime_power_representatives','iii',
 'Given a finite coefficient field of degree d<=Binput, residues have codes <(p^h)^(d*m).',
 'A bound depending only on p,h,m is impossible; the audit proves this using a Teichmueller lift of arbitrarily large residue degree.'),
('S03','New/Derivatives/FormalGroup/FiniteJetLinearDescent.lean','exists_finite_linear_solution_of_valuation_domain','iii',
 'If finite C and v lie in O_L and the system has an integral solution in O_Cp, it has one in O_L; reduce to a bounded residue search.',
 'This is faithful-flat descent over actual valuation domains, not yet an internal PRA algorithm. It removes auxiliary witness extension degrees only after the source coefficients and v are marked in L.'),
('S04','New/Derivatives/FormalGroup/FiniteJetResidueTableCode.lean','padicResidueTableWord_lt','i',
 'Multiplication-table code <(p^h)^(D^3) if [L:Qp]<=D, with exact digit readback.',
 'Finite arithmetic shadow is explicit; source is an ordinary Lean theorem over an already supplied finite local field.'),
('S05','New/Derivatives/FormalGroup/FiniteJetRecurrence.lean','translatedX_jet_coefficient_succ','i',
 'Finite Taylor coefficient recurrence after denominator clearing; companion recurrences for Y,g,theta are in the same file.',
 'Initial a1,g2 and identification with actual CM jets need a bounded field packet.'),
('S06','Lib/CM/FiniteCurveJetLocalField.lean','exists_curveJetLocalCoefficientField','iii',
 'Actual curve jet coefficients lie in one local field of degree <=24*h, where h is the quadratic class number.',
 'Degree-only existence is useful but does not provide a defining polynomial, integral basis, coefficient algorithms or height bound.'),
('S07','Lib/CM/FiniteTorsionJetField.lean','exists_torsionTheta_localCoefficientField','iii',
 'Actual finite shifted theta coefficients lie in one local field of degree <=24*h*(2*N^2)^2.',
 'Uses a finite orbit argument; a computable marked field and integral-coefficient packet are still needed.'),
('S08','New/Congruences/Selmer/FiniteReducedRows.lean','card_finiteReducedRows_le','i',
 'For k columns over finite Q, at most |Q|^k distinct rows occur, with unchanged kernel.',
 'Set.range cardinality is not a bounded algorithm deciding which rows occur; source row-membership witnesses are unbounded.'),
('S09','New/Congruences/Selmer/SelmerReducedSystem.lean','exists_finite_reduced_selmer_system','iii',
 'Kernel equivalence after reducing to <=|Q|^k distinct rows.',
 'The actual column count k, coefficient field and complete range membership remain unbounded.'),
('S10','New/Congruences/Selmer/SelmerResidueWords.lean','selmer_evaluated_residue_word_reads','i',
 'Given actual field K and m selected entries, word <(ell^h)^(m*[K:Qell]) with exact readback.',
 'This encodes supplied entries; it does not construct K or a complete finite row set.'),
('S11','New/Congruences/Selmer/SelmerIntegralCoefficientMap.lean','selmerCoefficientQuotientEquiv','iii',
 'Identify the given coefficient quotient with the integral-closure quotient in a supplied finite local field.',
 'The existence and effective presentation of that actual field are inputs.'),
]

# Exact token corrections are found by an anchored declaration scan; fail loudly.
def record(row, supp):
    id_, path, token, cls, consequence, blocker = row
    lines = (SRC/path).read_text().splitlines()
    hits = [(i,l) for i,l in enumerate(lines) if re.match(r'^(?:private |protected |noncomputable )*(?:theorem|lemma|def|abbrev)\s+'+re.escape(token)+r'(?:\s|\{|$)', l)]
    if len(hits) != 1:
        raise ValueError((path, token, hits))
    i,_ = hits[0]
    j=i
    while j+1<len(lines) and ':=' not in lines[j] and ' where' not in lines[j]: j+=1
    sig='\n'.join(lines[i:j+1])
    return {'id':id_, 'declaration_as_written':token, 'file':'grh/Lean/grh/src/'+path,
            'line':i+1, 'signature_end_line':j+1, 'signature':sig,
            'source_class':cls,'finite_consequence':consequence,'missing_obligation':blocker,
            'supplementary':supp,
            'source_url':f'https://github.com/VladimirReshetnikov/RH/blob/{COMMIT}/grh/Lean/grh/src/{path}#L{i+1}'}

def imports(module):
    p=SRC/Path(*module.split('.')).with_suffix('.lean')
    for l in p.read_text().splitlines():
        if l.startswith('import '):
            for m in l[7:].split():
                if (SRC/Path(*m.split('.')).with_suffix('.lean')).exists(): yield m

seen=set(); stack=['New.Reduction.MainInequality']
while stack:
    m=stack.pop()
    if m not in seen:
        seen.add(m); stack.extend(imports(m))

nodes=[record(r,False) for r in rows]+[record(r,True) for r in supplementary]
for n in nodes:
    module=n['file'].removeprefix('grh/Lean/grh/src/').removesuffix('.lean').replace('/','.')
    n['in_main_inequality_import_closure']=module in seen

# Edges point from a consumer to a prerequisite. An interface edge does not assert
# that the existence theorem is literally called in the consumer's proof term.
edges=[
 ('E06','E05','direct-call','Vacuum/Divisibility:242'),
 ('E12','E11','via-wrapper','OneSystem:421 calls exists_matrix_selmerModule_equiv, which calls E11 at 317'),
 ('E09','E08','direct-call','RowsFromEigensystems:521-522'),
 ('E16','E15','direct-call','RootsOfUnity:493-495'),
 ('E17','E14','direct-call','GeneralTheorem:404-406'),
 ('E17','E16','via-wrapper','GeneralTheorem:413 calls exists_rootsOfUnity_ellVal_eval_le, whose proof invokes E16 at 343'),
 ('E18','E17','direct-call','TwistingTheorem:418'),
 ('E22','E21','direct-call','DenominatorBound:1290'),
 ('E23','E09','direct-call','FitTwistsExist:488-490'),
 ('E23','E18','via-wrapper','FitTwistsExist:493 invokes exists_mFoldTwist_selmerLengthLe_inv_ratio_le'),
 ('E24','E23','direct-call','FitTwistsExist:525-526'),
 ('E25','E24','interface-provider','E25 assumes IsRegularFamily; E24 provides it'),
 ('S09','E12','direct-call','SelmerReducedSystem:36'),
 ('S09','S08','direct-call','SelmerReducedSystem:40'),
]

out={'commit':COMMIT,'scope':'Curated effectivity-boundary graph; not the complete statement dependency graph.',
     'source_class_note':'Class is the source statement/construction as presented. Class i supplementary entries denote a finite arithmetic shadow after the supplied field/matrix data are fixed; none is an iPRA derivation.',
     'local_import_closure_size':len(seen),'nodes':nodes,
     'edges':[dict(consumer=a,prerequisite=b,kind=k,evidence=e) for a,b,k,e in edges]}
(HERE/'effectivity_graph.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
with (HERE/'effectivity_graph.csv').open('w',newline='') as f:
    fields=['id','declaration_as_written','file','line','source_class','supplementary','in_main_inequality_import_closure','finite_consequence','missing_obligation','source_url']
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows({k:n[k] for k in fields} for n in nodes)
with (HERE/'source_signatures.md').open('w') as f:
    f.write('# Effectivity boundary: exact source signatures\n\nCommit `'+COMMIT+'`.\n\n')
    for n in nodes:
        f.write(f"## {n['id']}: {n['declaration_as_written']}\n\n")
        f.write(f"[Source]({n['source_url']}); line {n['line']}; class ({n['source_class']}); supplementary: {n['supplementary']}.\n\n")
        f.write('```lean\n'+n['signature']+'\n```\n\n')
        f.write('**Finite consequence:** '+n['finite_consequence']+'\n\n')
        f.write('**Remaining obligation:** '+n['missing_obligation']+'\n\n')
print(json.dumps({'nodes':len(nodes),'main_nodes':len(rows),'supplementary_nodes':len(supplementary),'edges':len(edges),'main_import_closure':len(seen),'supplementary_in_closure':[n['id'] for n in nodes if n['supplementary'] and n['in_main_inequality_import_closure']]},indent=2))
