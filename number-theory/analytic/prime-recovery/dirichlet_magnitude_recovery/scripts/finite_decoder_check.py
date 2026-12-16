#!/usr/bin/env python3
"""Illustrate the finite Gaussian decoder; numerical checks, not formal proof.

The input is an explicitly bounded truncation of log L for a character mod 7.
Uniform log-series truncation error <=1/series_cutoff is included in the ledger.
No external data or network is required.
"""
from __future__ import annotations
import json
import math
import csv
from fractions import Fraction
from pathlib import Path
import numpy as np

def primes_upto(n):
    sieve=np.ones(n+1,dtype=bool)
    sieve[:2]=False
    for p in range(2, math.isqrt(n)+1):
        if sieve[p]:
            sieve[p*p::p]=False
    return np.flatnonzero(sieve)

def char_table_mod7(index):
    table=np.zeros(7,dtype=np.complex128)
    for k in range(6):
        table[pow(3,k,7)]=np.exp(2j*math.pi*index*k/6)
    return table

def check_parameter_grid():
    """Exact rational error budget plus numerical Gaussian range checks."""
    records=[]
    for P in [2,3,7,20,100]:
        for eta in [Fraction(1),Fraction(1,4),Fraction(1,100)]:
            target=64*P*P/eta
            R=(target.numerator+target.denominator-1)//target.denominator
            ell=math.log(R)
            h=math.pi/(2*ell)
            T=4*P*math.sqrt(ell)
            J=math.ceil(16*P*ell*ell/math.pi)
            deterministic=Fraction(4*P*P,R)+Fraction(14*P*P,R*R)
            assert R>=256
            assert deterministic < eta/4
            assert 2*T*T*ell*ell >= 2*ell
            assert 2*T*T*ell*ell >= math.log(2)
            assert 8*T*T*ell*ell >= math.log(3)
            assert J*h >= 8*P*ell-1e-10
            assert J*h <= 8*P*ell+h+1e-10
            assert 2*J+1 <= 32*P*ell*ell/math.pi+3+1e-10
            # Do not evaluate the enormous alias exponents directly: their
            # comparison above avoids presenting underflow as an exact zero.
            grid=np.arange(-J,J+1,dtype=float)
            mass=float(np.sum(h/(math.sqrt(2*math.pi)*T)*
                np.exp(-(grid*h)**2/(2*T*T))))
            assert 0 < mass <= 2
            records.append({
                "P":P,"eta":str(eta),"R":R,"J":J,
                "sample_count":2*J+1,"half_height":J*h,
                "finite_weight_mass":mass,
                "deterministic_bound_exact":str(deterministic),
                "eta_over_four_exact":str(eta/4),
                "deterministic_bound":float(deterministic),
                "exact_rational_budget_passed":True,
                "numerical_range_checks_passed":True,
            })
    return records

def main():
    grid_checks=check_parameter_grid()
    P=7
    eta=.25
    t0=1.25
    R=math.ceil(64*P*P/eta)
    ell=math.log(R)
    h=math.pi/(2*ell)
    T=4*P*math.sqrt(ell)
    J=math.ceil(16*P*ell*ell/math.pi)
    j=np.arange(-J,J+1)
    tt=j*h
    w=h/(math.sqrt(2*math.pi)*T)*np.exp(-tt*tt/(2*T*T))
    cutoff=20000
    index=1
    table=char_table_mod7(index)
    ns=[]
    cs=[]
    for pp in primes_upto(cutoff):
        p=int(pp)
        power=p
        k=1
        while power<=cutoff:
            ns.append(power)
            cs.append(table[p%7]**k/k/(power*power))
            power*=p
            k+=1
    ns=np.array(ns,dtype=float)
    cs=np.array(cs,dtype=np.complex128)
    f=np.zeros_like(tt)
    for a in range(0,len(ns),128):
        logs=np.log(ns[a:a+128])
        f+=np.real(np.exp(-1j*np.outer(t0+tt,logs))@cs[a:a+128])
    noise_amplitude=1/(128*P*P)
    # Deterministic bounded noise concentrated against the p=5 real reading.
    noise=noise_amplitude*np.sign(np.cos((t0+tt)*math.log(5)))
    data=f+noise
    # Export positive magnitude readings. The guaranteed error model in this
    # demonstration is logarithmic, not the raw additive budget of the separate
    # raw-magnitude corollary. Applying log recovers the demonstrated input.
    raw_magnitudes=np.exp(data)
    assert np.all(raw_magnitudes>0)
    total_log_noise=noise_amplitude+1/cutoff
    allowed_log_noise=1/(64*P*P)
    assert total_log_noise < allowed_log_noise
    prime_pool=[int(p) for p in primes_upto(P)]
    recovered={}
    for p in prime_pool:
        z=2*p*p*np.exp(1j*t0*math.log(p))*np.dot(w*data,np.exp(1j*tt*math.log(p)))
        truth=table[p%7]
        recovered[str(p)]={
          "estimate":[float(z.real),float(z.imag)],
          "true_value":[float(truth.real),float(truth.imag)],
          "absolute_error":float(abs(z-truth)),
        }
    distances={}
    for candidate in range(6):
        cand=char_table_mod7(candidate)
        distances[str(candidate)]=max(
          abs(complex(*recovered[str(p)]["estimate"])-cand[p%7])
          for p in prime_pool)
    decoded=min(distances,key=distances.get)
    assert decoded==str(index)
    max_error=max(x["absolute_error"] for x in recovered.values())
    exact_bound=4*P*P/R+14*P*P/(R*R)+4*P*P*total_log_noise
    assert max_error < exact_bound < .125
    poisson_checks=[]
    for u in [0., math.log(2), math.log(3/2), math.log(4)]:
        lhs=np.dot(w,np.exp(1j*tt*u))
        # k=0 dominates enormously for this test, but include +/-2 aliases.
        rhs=sum(math.exp(-T*T*(u-4*k*ell)**2/2) for k in range(-2,3))
        error=float(abs(lhs-rhs))
        assert error < 2/(R*R)+1e-12
        poisson_checks.append({"frequency":u,"truncation_error":error})
    result={
       "status":"passed; numerical illustration, not interval-certified",
       "parameters":{"P":P,"eta":eta,"t0":t0,"R":R,"ell":ell,"h":h,"T":T,"J":J},
       "sample_count":len(j),"half_height":float(J*h),
       "weight_mass":float(w.sum()),"series_cutoff":cutoff,
       "log_series_uniform_tail_bound":1/cutoff,
       "added_noise_bound":noise_amplitude,
       "total_log_noise_bound":total_log_noise,
       "allowed_log_noise":allowed_log_noise,
       "theorem_error_bound":exact_bound,"maximum_observed_error":max_error,
       "recovered_prime_values":recovered,
       "candidate_max_errors":{k:float(v) for k,v in distances.items()},
       "true_character_index":index,"decoded_character_index":int(decoded),
       "poisson_checks":poisson_checks,
       "parameter_grid":grid_checks,
       "parameter_grid_case_count":len(grid_checks),
       "exported_data":{
          "filename":"finite_decoder_samples.csv",
          "row_count":len(j),
          "columns":["j","height","observed_magnitude"],
          "error_model":"Absolute error in log magnitude; no raw additive noise claim.",
          "log_magnitude_error_bound":total_log_noise,
          "multiplicative_relative_error_bound":math.expm1(total_log_noise),
          "minimum_observed_magnitude":float(raw_magnitudes.min()),
          "maximum_observed_magnitude":float(raw_magnitudes.max()),
       },
    }
    results_dir=Path(__file__).resolve().parent.parent/"results"
    results_dir.mkdir(parents=True,exist_ok=True)
    with (results_dir/"finite_decoder_samples.csv").open("w",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(["j","height","observed_magnitude"])
        for jj,height,magnitude in zip(j,t0+tt,raw_magnitudes):
            writer.writerow([int(jj),format(float(height),".17g"),
                             format(float(magnitude),".17g")])
    out=results_dir/"finite_decoder_check.json"
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({
        "status":result["status"],"parameter_grid_cases":len(grid_checks),
        "sample_count":len(j),"maximum_observed_error":max_error,
        "theorem_error_bound":exact_bound,"decoded_character_index":int(decoded),
        "json_file":str(out),"data_file":str(results_dir/"finite_decoder_samples.csv"),
    },indent=2))
if __name__=="__main__":
    main()

