#!/usr/bin/env python3
"""Audit changed analytic gate and completed independent selected-case records.
All comparisons use integers/Fraction; selected case 124 is not a full forest.
"""
from pathlib import Path
from fractions import Fraction as F
import argparse,hashlib,json,re
HERE=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--source',type=Path,default=HERE/'verify_independent.cpp')
parser.add_argument('--records',type=Path,default=HERE.parent/'verification/independent')
parser.add_argument('--output',type=Path,default=HERE.parent/'verification/independent/independent_1635_selected_checked.json')
a=parser.parse_args()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
expected='307c2f9523c6459932a48fb16bb7d920a064aba615faf6db527d9be49585aa73'
assert sha(a.source)==expected
source=a.source.read_text()
coeff=[1250,-3750,4500,-3040,1208,-250,20]
assert 'gap_coefficients[7]={1250,-3750,4500,-3040,1208,-250,20}' in source
assert 'Big(tn)*2500>Big(4107)*td || Big(en)*5000<Big(321)*dd' in source
assert 'Big(gn-2*dd)*100>Big(7)*dd' in source
assert 'td>200' in source and 'dd>8192' in source
# Bound every changed-gate partial sum for every admitted native startup input.
ddmax=8192;enmax=574 # outward integer bound on 7*8192/100
abs_sum=sum(abs(c)*enmax**k*ddmax**(6-k)for k,c in enumerate(coeff))
gate_max=max(200*abs_sum,625*332*ddmax**6)
assert gate_max<2**101
# The remaining exact engine is unchanged and retains its existing principal bound.
q=2**19;s=6*q
principal=42372*10**6*200*q*s**3
assert principal<2**127
# Actual authorization.
en=16922-2*8192;dd=8192
n=sum(c*en**k*dd**(6-k)for k,c in enumerate(coeff))
margin=F(n,625*dd**6)-F(327,200)
assert margin>0
manifest_path=a.records/'independent_1635_selected_manifest.json'
manifest=json.loads(manifest_path.read_text())
assert manifest['source_sha256']==expected
assert manifest['parameters']==[124,125,327,200,16922,8192,16922]
assert manifest['native_gmp_counters_agree'] is True
records=[]
keys=['nodes','proof','empty','depth_splits','bin_splits','chambers','defect','maxdepth']
for mode in ['native','gmp']:
 log=a.records/f'independent_1635_124_{mode}.log'
 t=log.read_text()
 assert t.startswith('INDEPENDENT theta=327/200 D=16922/8192 gapD=16922/8192 R=35343/10000 Q=2^19\n')
 assert ('Arithmetic: GMP arbitrary precision' if mode=='gmp'else 'Arithmetic: signed 128-bit integers') in t
 lines=t.splitlines();case=[x for x in lines if x.startswith('case=')]
 assert len(case)==1 and case[0].startswith('case=124 ')
 assert lines[-1].startswith('PARTIAL INDEPENDENT PASS range=[124,125) ')
 assert not any(x.startswith(('FAIL','UNRESOLVED'))for x in lines)
 counts={k:int(re.search(rf'\b{k}=(\d+)',case[0])[1])for k in keys}
 last={k:int(re.search(rf'\b{k}=(\d+)',lines[-1])[1])for k in keys}
 assert counts==last
 assert counts['nodes']==1+2*counts['depth_splits']+4*counts['bin_splits']+3*counts['chambers']
 assert counts['nodes']==counts['proof']+counts['empty']+counts['depth_splits']+counts['bin_splits']+counts['chambers']
 run=next(x for x in manifest['runs']if x['mode']==mode)
 assert run['return_code']==0 and run['log_sha256']==sha(log) and run['counters']==counts
 records.append({'mode':mode,'log_sha256':sha(log),'counts':counts,'recorded_return_code':0})
assert records[0]['counts']==records[1]['counts']
result={'source_sha256':expected,'source_change':'Only the original analytic gap gate changed to frozen Psi with exact range guards; finite engine unchanged. See independent_new.diff.','new_gate_all_parameter_partial_sum_bound':gate_max,'new_gate_bits':gate_max.bit_length(),'new_gate_below_2_101':True,'unchanged_engine_principal_bound':principal,'engine_below_signed_128':True,'actual_Psi_margin':str(margin),'records':records,'native_gmp_counters_agree':True,'selected_cases':[124],'complete_independent_forest':False,'all_checks_passed':True}
a.output.write_text(json.dumps(result,indent=2)+'\n')
print('PASS exact analytic gate and independent selected records',records[0]['counts'])
print('New gate range bound',gate_max,'<2^101')
print('Wrote',a.output)
