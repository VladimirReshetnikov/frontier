#!/usr/bin/env python3
"""Check that the fixed entry point includes unchanged proof computations.

The recorded source is retained verbatim.  The included core changes only
the name of main and adds return 0, which is required when it is no longer
the special C++ main function.  Parameters are supplied by verify.cpp.
"""
from pathlib import Path
import hashlib,json
ROOT=Path(__file__).resolve().parents[1]
source=(ROOT/'code/primary_executed.cpp').read_text()
expected=source.replace('int main(int argc,char**argv){',
                        'int recorded_parameterized_main(int argc,char**argv){')
position=expected.rfind('}')
expected=expected[:position]+' return 0;\n'+expected[position:]
core=(ROOT/'code/primary_core.inc').read_text()
assert core==expected
assert hashlib.sha256(source.encode()).hexdigest()==\
    'e36864bb8d6d9d97ccd861724fb3307eb894b32679f1534b1738e61d90079057'
wrapper=(ROOT/'code/verify.cpp').read_text()
assert '#include "primary_core.inc"' in wrapper
assert 'tn[]="1621",td[]="1000",dn[]="135527",dd[]="65536"' in wrapper
assert 'recorded_parameterized_main(7,fixed)' in wrapper
result={'status':'PASS: proof computations unchanged',
        'recorded_source_sha256':hashlib.sha256(source.encode()).hexdigest(),
        'fixed_core_sha256':hashlib.sha256(core.encode()).hexdigest(),
        'fixed_entry_sha256':hashlib.sha256(wrapper.encode()).hexdigest(),
        'changes':['rename main','supply its explicit successful return value',
                   'fixed-parameter entry point with range validation and exact gap assertions']}
(ROOT/'verification/entry_point_checked.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
