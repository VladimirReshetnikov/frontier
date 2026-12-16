#!/usr/bin/env python3
"""Reproduce the exact supplementary checks and compressed witnesses.

All mathematical checks here use arbitrary-precision integers.
These checks certify the supplied finite examples; the paper proves the
universal statements. Run from any working directory.
"""
from fractions import Fraction
import json
from pathlib import Path
from verify_core import analyze_configuration, choose_two, has_four_direction_normal_form
from exact_witness import make_witness, four_squares, envelope

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "checks"
OUT.mkdir(exist_ok=True)

def save(name, value):
    (OUT/name).write_text(json.dumps(value, indent=2, sort_keys=True)+"\n", encoding="utf-8")

def check_base_families():
    count = 0
    for N in range(3, 501):
        a,b,m = N//3, (N+1)//3, (N+2)//3
        records = []
        for k in range((m+1)//2, m+1):
            cols = [((1,0),a),((0,1),b),((1,1),k),((1,-1),m-k)]
            st=analyze_configuration(cols)
            assert st["energy_E"] == envelope(N, st["z"])
            records.append(st["z"])
            count += 1
        for ell in range(N//3,0,-1):
            cols=[((1,0),N-2*ell),((0,1),ell),((1,1),ell)]
            st=analyze_configuration(cols)
            assert st["energy_E"] == envelope(N,st["z"])
            records.append(st["z"])
            count += 1
        records=sorted(set(records+[choose_two(N)]))
        assert 36*records[0] <= 5*N*N
        assert all(0 < v-u < 2*N for u,v in zip(records,records[1:]))
    return {"N_min":3,"N_max":500,"configurations":count,"status":"PASS"}

def check_sharpness():
    records=[]
    for m in [4,10,30,100,1000,1000000]:
        for s in sorted({1,max(1,m//100),max(1,m//10),m//2}):
            cols=[((1,0),m-s),((0,1),m-s),((1,1),m-s),
                  ((1,2),s),((2,1),s),((1,-1),s)]
            st=analyze_configuration(cols)
            delta=st["defect_identity"]["left_E_minus_parity_bound"]
            assert delta == 24*s*s
            assert st["z"] == 3*choose_two(m-s)+3*choose_two(s)
            assert st["energy_E"] == 3*m*m+12*m*s+12*s*s
            # Deleting two alternative classes constructs the upper distance.
            retained=cols[:4]
            assert has_four_direction_normal_form(retained)
            assert min(count for _,count in cols)==s
            # Six distinct directions and four available target directions
            # force deletion of at least two full classes, hence at least 2s.
            assert (2*s)**2*6 == delta
            records.append({"m":m,"s":s,"n":3*m,"delta":delta,
                            "optimal_deletion_count":2*s,"energy":st["energy_E"],
                            "zero_count":st["z"]})
    return {"status":"PASS","cases":records}

def check_exact_witnesses():
    specs=[
        (100000,Fraction(5,36)),(100000,Fraction(7,50)),
        (100000,Fraction(3,20)),(100000,Fraction(1,6)),
        (100000,Fraction(1,5)),(100000,Fraction(2,5)),
        (1000000,Fraction(5,36)-Fraction(1,1000)),
        (10000000,Fraction(49,100)),
        (1000000,Fraction(3,20)),
        (100000000,Fraction(3,20)),
        (10000000000,Fraction(3,20)),
    ]
    records=[]
    for n,c in specs:
        z=c.numerator*n*n//c.denominator
        witness=make_witness(n,z)
        cols=[(tuple(row["vector"]),row["multiplicity"]) for row in witness["columns"]]
        st=analyze_configuration(cols)
        assert st["n"]==n and st["z"]==z
        assert st["minor_gcd_D"]==1
        assert st["energy_E"]==witness["energy"]
        assert st["gram_matrix"]==witness["gram"]
        witness["independent_core_check"]="PASS"
        records.append(witness)
    save("exact_z_large_witness.json",records[-1])
    return {"status":"PASS","scope":"Upper witnesses, not asserted finite minimizers",
            "cases":records}

def main():
    # Each square representation is independently checked by addition.
    for d in range(10000):
        squares=four_squares(d)
        assert all(isinstance(x,int) and x>=0 for x in squares)
        assert sum(x*x for x in squares)==d
    base=check_base_families()
    sharp=check_sharpness()
    witnesses=check_exact_witnesses()
    save("base_family_checks.json",base)
    save("sharp_stability_checks.json",sharp)
    save("exact_count_checks.json",witnesses)
    receipt={
        "status":"PASS",
        "arithmetic":"Python arbitrary-precision integers",
        "four_square_deficits_checked":10000,
        "base_family_configurations_checked":base["configurations"],
        "sharpness_cases_checked":len(sharp["cases"]),
        "exact_count_witnesses_independently_checked":len(witnesses["cases"]),
        "scope":"Finite identities and witnesses; universal results proved in paper.tex"
    }
    save("supplementary_verification.json",receipt)
    print(json.dumps(receipt,sort_keys=True))

if __name__=="__main__":
    main()

