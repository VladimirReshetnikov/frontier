#!/usr/bin/env python3
"""Locate and hash the source declarations used by the research report."""
from pathlib import Path
import argparse,csv,hashlib,json,re

SHA='161683ec208cf08df64e35d3e159e0d74dd7407f'
BASE='pra/Derivations/Lean/IPRADerivations/AnalyticNumberTheory/GRH/Completion/'
LANDMARKS={
 'StripGridFinal':['stripLength','rh_of_strip_grid_at','rh_of_strip_grid_eventually'],
 'GridCoverSchema':['gridMargin','gridMarginMirror','grid_of_columns'],
 'VerticalBoundAbstract':['window_two_sided','step_of_bound'],
 'VerticalCentreBound':['centre_two_sided'],
 'VerticalDominationCentre':['vert_window_domination_three'],
 'VerticalDominationPower':['step_power_three'],
 'VerticalMassCentre':['mass_side_of_centre_three'],
 'VerticalMassFoot':['foot_centre_bound','mass_side_at_foot'],
 'VerticalMassFamily':['massPayBody','massInputs'],
 'FootJoinHalfStart':['vertical_start_half_core','vertical_start_half'],
 'FinitePolePilotTail':['tail_distance'],
 'AgreementChainClock':['chainDemand','demand_step'],
 'VerticalAgreementModel':['anchor_germ_side','headed_model_side'],
 'VerticalAgreementCentre':['vertical_centre_agreement'],
 'FinePositionVertical':['fine_unit_step_margin_explicit','fine_vertical_margin'],
 'VerticalSchemaLift':['two_sided_schema_of_vertical','two_sided_schema_of_mirror','fine_vertical_margin_of_schema'],
 'PositivityBoundAbstract':['positivity_upper'],
 'PositivityBoundCentre':['centre_upper'],
 'PositivityBoundTwisted':['root_sum_bounded'],
 'RealSegmentCut':['real_segment_margin_explicit'],
 'RealSegmentApart':['between_margin','point_factor_principal'],
 'HeadGermCentre':['headed_centre'],
 'HeadGermAgreement':['headed_polar_path'],
 'HeadGermStart':['headed_anchored_start_overlap'],
 'HeadGermNodes':['headPosWeight','headNegWeight','headArgument'],
 'WideTransformCap':['rotated_column_dominated','wide_phase_cap'],
 'ChartDictionaryPhases':['expPhase','exp_phase_bounds'],
 'ActualScheduleFamily':['stage_free'],
 'ActualScheduleWindow':['stageFree'],
 'PoleSumFactor':['polarSide'],
 'PoleSumAnchor':['anchor_scaled_cap','anchorSide'],
 'NodeJoinGrid':['nodeExp','nodeGrid'],
 'NodeJoinMass':['nodeNorm'],
 'NodeArgumentsReduction':['row_of_exp'],
 'FarRightPrincipalReduced':['far_right_point_reduced'],
 'StartOverlapStage':['diskContext'],
 'LogDerivGermDisk':['log_deriv_germ'],
 'LogDerivGermCauchy':['disk_slope','disk_increment'],
 'LogDerivGermOverlap':['log_deriv_overlap'],
 'FinePositionApart':['fine_point_caps','fine_factor_nonprincipal','fine_factor_principal'],
 'FinePositionMargin':['fine_root_stage'],
 'PoleSumAlgebra':['regular_eq_reference'],
 'PoleSumChart':['polar_chart_error'],
 'DecayScheduleFeasible':['decayConst','decayExponent','decayCutoff'],
 'DecayScheduleSmall':['decayPrecisionLevel'],
 'SplitLogDerivQuotient':['split_log_derivative_disk'],
 'ReferenceModelReal':['regular_bounded'],
 'FarRightPrincipalClosed':['principalRoots'],
}
EXTRA={
 'pra/Derivations/Lean/IPRADerivations/AnalyticNumberTheory/GRH/Primes/Windows/PrimeRemainderCauchyScaledCircle.lean':['coefficient_bound'],
 'pra/Derivations/Lean/IPRADerivations/AnalyticNumberTheory/GRH/Evaluators/Principal/Taylor/PrincipalTaylorStageAgreement.lean':['firstStage','observationStage','queryStage'],
 'pra/Derivations/Lean/IPRADerivations/AnalyticNumberTheory/GRH/Evaluators/Shared/RetainedLocalComparisonSchedule.lean':['scale','degreeStage'],
 'pra/Derivations/Lean/IPRADerivations/AnalyticNumberTheory/GRH/Evaluators/Quartic/Taylor/QuarticTaylorBudgets.lean':['termCountFor'],
}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--repo',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
    a.output.mkdir(parents=True,exist_ok=True);rows=[];missing=[];file_records=[]
    entries={BASE+file+'.lean':list(names) for file,names in LANDMARKS.items()}
    entries.update(EXTRA)
    report_root=Path(__file__).resolve().parent.parent
    for tex in report_root.glob('*.tex'):
        report=tex.read_text()
        for file,name in re.findall(r'\\src\{([^}]+)\}\{([^}]+)\}',report):
            names=entries.setdefault(BASE+file+'.lean',[])
            if name not in names:names.append(name)
        for file in re.findall(r'\\filecite\{([^}]+)\}',report):
            entries.setdefault(BASE+file+'.lean',[])
    for rel,names in entries.items():
        p=a.repo/rel;file=p.stem
        if not p.exists():missing.append(rel);continue
        s=p.read_text();lines=s.splitlines();digest=hashlib.sha256(p.read_bytes()).hexdigest()
        file_records.append({'path':rel,'sha256':digest})
        for name in names:
            hits=[i+1 for i,line in enumerate(lines)
                  if re.search(r'\b(?:theorem|lemma|def|abbrev|structure)\s+'+re.escape(name)+r'\b',line)]
            if not hits:missing.append(file+'.'+name);continue
            line=hits[0]
            rows.append(dict(module=file,declaration=name,path=rel,line=line,sha256=digest,
                url=f'https://github.com/VladimirReshetnikov/RH/blob/{SHA}/{rel}#L{line}'))
    with (a.output/'source_anchors.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['module','declaration','path','line','sha256','url']);w.writeheader();w.writerows(rows)
    (a.output/'source_audit.json').write_text(json.dumps({'commit':SHA,'source_files':len(entries),
      'declarations_located':len(rows),'missing':missing,
      'files':file_records,
      'scope':'Exact source anchors and file hashes; not a re-verification of all original proofs.'},indent=2)+'\n')
    print(json.dumps({'declarations':len(rows),'missing':missing},indent=2))
    return bool(missing)

if __name__=='__main__':raise SystemExit(main())
