#!/usr/bin/env python3
"""Higher-n illustrations. Reuses exact identities from check_ensemble.py.

Example:
  python3 code/check_ensemble_extended.py --zeros data/numerical_extended/zeros_approx.txt --output-dir rerun_extended

Full xi coefficients use an individual saddle per n and 70-digit Cauchy
quadrature, repeated at 90 digits. Finite probabilities use a stable float64
Poisson-binomial dynamic program. Input zero ordinates have nine decimal
places. These are non-certified numerical illustrations, not proofs.
"""

from __future__ import annotations

import argparse
import bisect
import hashlib
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np

from check_ensemble import (xi, saddle, mean_variance, cauchy_coefficients,
                            rational_conditioning_check, write_csv, string,
                            delete_weight)


def normalized_contour(radius, nodes):
    normalizer = xi(mp.mpf('.5')+radius)
    result = np.empty(nodes, dtype=np.complex128)
    for k in range(nodes//2+1):
        value = xi(mp.mpf('.5')+radius*mp.exp(mp.pi*1j*k/nodes))/normalizer
        result[k] = complex(value)
        if 0 < k < nodes//2:
            result[nodes-k] = complex(value).conjugate()
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--zeros',type=Path,required=True)
    parser.add_argument('--output-dir',type=Path,default=Path(__file__).parent/'numerical_extended')
    parser.add_argument('--n',default='16,32,64,128')
    parser.add_argument('--precision',type=int,default=70)
    args=parser.parse_args()
    n_values=sorted({int(n) for n in args.n.split(',')})
    assert n_values and min(n_values)>0 and args.precision>=40
    mp.mp.dps=args.precision
    source=args.zeros.read_bytes()
    lines=[line.strip() for line in source.decode().splitlines() if line.strip()]
    gamma=np.array([float(line) for line in lines],dtype=np.float64)
    assert len(gamma)>0 and gamma[0]>0 and np.all(np.diff(gamma)>=0)
    maximum_rows,joint_rows,bulk_rows,saddle_rows=[],[],[],[]
    coefficient_checks,skipped=[],[]
    maximum_cutoff=0.
    for n in n_values:
        radius=saddle(n)
        mean,variance=mean_variance(radius)
        nodes=4*n+128
        # Extract only coefficient n at its own saddle: no tiny c_0 subtraction.
        values,alias=cauchy_coefficients(n,radius,nodes,orders=[n])
        z_n=values[0]
        with mp.workdps(args.precision+20):
            comparison,_=cauchy_coefficients(n,radius,2*nodes,orders=[n])
            stability=abs(z_n/comparison[0]-1)
        assert z_n>0 and stability<mp.mpf('1e-35')
        full_f=xi(mp.mpf('.5')+radius)/xi(mp.mpf('.5'))
        conditioning=z_n*radius**(2*n)/full_f
        log_full_f=float(mp.log(full_f))
        conditioning_float=float(conditioning)
        a=(9*mp.pi*radius**2/mp.log(radius))**(mp.mpf(1)/3)
        b=radius**2*mp.log(radius)/mp.pi
        p=float(radius)**2/(float(radius)**2+gamma**2)
        # Extended precision accumulation reduces the cancellation in log tail mass.
        log_prefix=np.cumsum(np.log1p((float(radius)/gamma)**2).astype(np.longdouble))
        coefficient_checks.append({'n':n,'radius':string(radius),'nodes':nodes,
                                   'comparison_nodes':2*nodes,
                                   'relative_change':string(stability),
                                   'alias_probability_bound':string(alias),
                                   'Z_n':string(z_n)})
        saddle_rows.append({'n':n,'R':string(radius),'A':string(a),'B':string(b),
                            'variance':string(variance),'variance_over_n':string(variance/n),
                            'Z_n':string(z_n),'conditioning_probability':string(conditioning)})
        requested=[]
        for y in (.5,1.,2.):
            cutoff=float(b)*y
            if cutoff>=gamma[-1]:
                skipped.append({'n':n,'y':y,'cutoff':cutoff,
                                'reason':'Beyond last supplied ordinate; no truncated substitute computed.'})
                continue
            high=int(np.searchsorted(gamma,cutoff,side='right'))
            requested.append((y,cutoff,high))
            maximum_cutoff=max(maximum_cutoff,cutoff)
        target_indices={h for _,_,h in requested}
        # Each starting index corresponds to forcing every lower label into S.
        probabilities={}
        for x in (0.,.5,1.,2.):
            low=0 if x==0 else int(np.searchsorted(gamma,float(a)*x,side='right'))
            if low>n:
                for high in target_indices:
                    probabilities[(x,high)]=0.
                continue
            degree=n-low
            forced_probability=float(np.prod(p[:low],dtype=np.float64))
            coeff=np.zeros(degree+1,dtype=np.float64)
            coeff[0]=1.
            for high in sorted(target_indices):
                if high<low:
                    probabilities[(x,high)]=0.
            current=low
            for high in sorted(h for h in target_indices if h>=low):
                for q in p[current:high]:
                    if degree:
                        coeff[1:]=coeff[1:]*(1-q)+coeff[:-1]*q
                    coeff[0]*=1-q
                current=high
                lp=0. if high==0 else float(log_prefix[high-1])
                no_tail=math.exp(lp-log_full_f)
                probability=forced_probability*coeff[degree]*no_tail/conditioning_float
                assert -1e-8<=probability<=1+1e-8
                probabilities[(x,high)]=probability
        for y,cutoff,high in requested:
            maximum_rows.append({'n':n,'y':y,'cutoff':cutoff,'included_zero_labels':high,
                                 'probability_max_le_cutoff':probabilities[(0.,high)],
                                 'limit_exp_minus_inverse_y':math.exp(-1/y)})
            for x in (.5,1.,2.):
                joint_rows.append({'n':n,'x':x,'y':y,'omission_cutoff':float(a)*x,
                                   'maximum_cutoff':cutoff,
                                   'joint_probability':probabilities[(x,high)],
                                   'joint_limit':math.exp(-x**3-1/y)})
        # Coefficient of t^n in G(t) sum_{prefix} p_j t/(1-p_j+p_j t)
        # is E[K_prefix 1_{K=n}]. Contour alias error is negligible at these nodes.
        contour=normalized_contour(radius,nodes)
        t=np.exp(2j*np.pi*np.arange(nodes)/nodes)
        phase=np.exp(-2j*np.pi*n*np.arange(nodes)/nodes)
        weighted=contour*phase
        partial=np.zeros(nodes,dtype=np.complex128)
        previous=0
        for x in (.5,1.,2.,4.):
            cutoff=float(radius)*x
            if cutoff>=gamma[-1]:
                raise ValueError('Zero table too short for requested bulk cutoff')
            prefix=int(np.searchsorted(gamma,cutoff,side='right'))
            for q in p[previous:prefix]:
                partial+=q*t/(1-q+q*t)
            previous=prefix
            expected=float(np.real(np.mean(weighted*partial)))/conditioning_float/n
            assert -1e-8<=expected<=1+1e-8
            integral=mp.quad(lambda u:mp.log(u)/(1+u*u),[0,mp.mpf(x)])
            leading=2*mp.atan(x)/mp.pi
            corrected=leading+2*integral/(mp.pi*mp.log(radius/(2*mp.pi)))
            bulk_rows.append({'n':n,'x':x,'cutoff':cutoff,'zero_labels_in_prefix':prefix,
                              'expected_selected_fraction':expected,
                              'half_cauchy_cdf':float(leading),
                              'first_logarithmic_correction_cdf':float(corrected),
                              'correction_minus_exact_expectation':float(corrected)-expected})
            maximum_cutoff=max(maximum_cutoff,cutoff)
    # An independent positive-coefficient mp implementation generated n=16 earlier.
    reference=Path(__file__).resolve().parent.parent/'data'/'numerical'/'maximum_cdf.csv'
    validation=[]
    if reference.exists() and 16 in n_values:
        import csv
        refs=list(csv.DictReader(reference.open()))
        for row in maximum_rows:
            if row['n']==16:
                old=next(r for r in refs if int(r['n'])==16 and float(r['y'])==row['y'])
                difference=abs(row['probability_max_le_cutoff']-float(old['probability_max_le_cutoff']))
                assert difference<1e-10
                validation.append({'n':16,'y':row['y'],'difference_from_mp_positive_coefficients':difference})
    regenerated_validation=[]
    if 16 in n_values:
        r16=saddle(16)
        e16,_=cauchy_coefficients(16,r16,192)
        count=int(np.searchsorted(gamma,float(r16),side='right'))
        total=mp.mpf(0)
        for j in range(1,count+1):
            exactish_gamma=mp.im(mp.zetazero(j))
            weight=1/exactish_gamma**2
            remaining=delete_weight(e16[:16],weight)
            total+=weight*remaining[15]/e16[16]
        reference_fraction=total/16
        observed=next(row['expected_selected_fraction'] for row in bulk_rows
                      if row['n']==16 and row['x']==1.)
        difference=abs(float(reference_fraction)-observed)
        assert difference<1e-10
        regenerated_validation.append({'n':16,'x':1.,'regenerated_zero_count':count,
            'method':'mpmath.zetazero at working precision, followed by independent coefficient deletion.',
            'reference_fraction':string(reference_fraction),
            'difference_from_contour_with_rounded_zeros':difference})
    args.output_dir.mkdir(parents=True,exist_ok=True)
    used=int(np.searchsorted(gamma,maximum_cutoff,side='right'))+1
    (args.output_dir/'zeros_approx.txt').write_text('\n'.join(lines[:used])+'\n')
    write_csv(args.output_dir/'maximum_cdf.csv',maximum_rows)
    write_csv(args.output_dir/'joint_edge_cdf.csv',joint_rows)
    write_csv(args.output_dir/'bulk_expected_cdf.csv',bulk_rows)
    write_csv(args.output_dir/'saddles_and_normalizers.csv',saddle_rows)
    result={'status':'All checks passed; illustrations are numerical and not interval-certified.',
            'n_values':n_values,'full_coefficient_precision':args.precision,
            'finite_cdf_arithmetic':'float64 Poisson-binomial dynamic program; long-double logarithmic accumulation.',
            'bulk_arithmetic':'float64 complex arithmetic after high-precision xi contour evaluation.',
            'zero_input':{'file':args.zeros.name,'sha256':hashlib.sha256(source).hexdigest(),
                          'input_count':len(gamma),'used_count_including_coverage_witness':used,
                          'source':'https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1',
                          'precision_note':'Nine decimal places; not certified interval enclosures.'},
            'exact_identity_check':rational_conditioning_check(),
            'coefficient_checks':coefficient_checks,'comparison_to_independent_mp_dp':validation,
            'bulk_regenerated_zero_validation':regenerated_validation,
            'skipped_events':skipped,'no_simulation':True,
            'normalizers':'Full xi coefficients; no finite-zero tail truncation in denominator.'}
    (args.output_dir/'checks.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'status':result['status'],'n_values':n_values,'used_zeros':used,
                      'skipped_events':skipped,'mp_comparison':validation},indent=2))


if __name__=='__main__':
    main()
