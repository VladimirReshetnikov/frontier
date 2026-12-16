#!/usr/bin/env python3
"""Exact finite illustrations for pi_smooth_radices.tex; Python 3 standard library.

These checks certify finite digits and combinatorial counts. They do not test
CPST, ineffective asymptotic thresholds, or normality.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parents[1]


def atan_interval(a, scale):
    """Integer endpoints enclosing scale*atan(1/a), from alternating series."""
    low = high = 0
    power, k = a, 0
    while True:
        denominator = (2*k+1)*power
        term_floor = scale//denominator
        if term_floor == 0:
            # Entire alternating remainder has magnitude <= its first term < 1.
            if k % 2 == 0:
                high += 1
            else:
                low -= 1
            return low, high, k
        term_ceil = (scale+denominator-1)//denominator
        if k % 2 == 0:
            low += term_floor
            high += term_ceil
        else:
            low -= term_ceil
            high -= term_floor
        power *= a*a
        k += 1


def pi_interval(bits=8192):
    scale = 1 << (bits+64)
    a0,a1,na = atan_interval(5,scale)
    b0,b1,nb = atan_interval(239,scale)
    low,high = 16*a0-4*b1,16*a1-4*b0
    assert low < high
    assert low//(1<<64) == high//(1<<64)
    return low, high, scale, {'certified_binary_places':bits,
        'working_binary_places':bits+64,'atan5_terms':na,'atan239_terms':nb,
        'interval_width_numerator':high-low}


def floor_certified(low,high,scale,multiplier):
    a,b = multiplier*low//scale,multiplier*high//scale
    assert a == b, ('insufficient precision',multiplier)
    return a


def block(low,high,scale,u,base,length):
    modulus = base**length
    return floor_certified(low,high,scale,u*modulus) - modulus*floor_certified(low,high,scale,u)


def radix_word(low,high,scale,bases):
    out=[]
    u=1
    integer=floor_certified(low,high,scale,u)
    for base in bases:
        u*=base
        nxt=floor_certified(low,high,scale,u)
        digit=nxt-base*integer
        assert 0<=digit<base
        out.append((base,digit))
        integer=nxt
    return out


def longest_repeat(word):
    """LCP of adjacent lexicographically sorted suffixes; overlaps allowed."""
    order=sorted(range(len(word)), key=lambda i:word[i:])
    best=0
    for i,j in zip(order,order[1:]):
        k=0
        while i+k<len(word) and j+k<len(word) and word[i+k]==word[j+k]:
            k+=1
        best=max(best,k)
    return best


def smooth(primes,limit):
    values=[1]
    for p in primes:
        fresh=[]
        for u in values:
            v=u
            while v<=limit:
                fresh.append(v)
                v*=p
        values=fresh
    return sorted(values)


def additive_statistics(low,high,scale,n,length):
    modulus=16**length
    blocks=[block(low,high,scale,16**i,16,length) for i in range(n)]
    unordered=Counter()
    ordered=Counter()
    for i,j in combinations_with_replacement(range(n),2):
        residue=(blocks[i]+blocks[j])%modulus
        unordered[residue]+=1
        ordered[residue]+=1 if i==j else 2
    total=n*(n+1)//2
    energy=sum(c*c for c in ordered.values())
    trivial=2*n*n-n
    assert sum(unordered.values())==total
    assert sum(ordered.values())==n*n
    assert energy>=trivial
    return {'starts':n,'hex_block_length':length,'multisets':total,
        'distinct_pair_sums_mod_16_to_length':len(unordered),
        'colliding_multiset_pairs':sum(c*(c-1)//2 for c in unordered.values()),
        'ordered_energy':energy,'trivial_ordered_energy':trivial,
        'excess_energy':energy-trivial}


def binary_h_sum_statistics(low,high,scale,n,stride,h,length=64):
    modulus=1<<length
    blocks=[block(low,high,scale,2**(stride*i),2,length) for i in range(n)]
    sums=sorted((sum(blocks[i] for i in indices)%modulus,indices)
        for indices in combinations_with_replacement(range(n),h))
    assert len({x for x,_ in sums})==len(sums)
    gaps=[(right[0]-left[0],left[1],right[1]) for left,right in zip(sums,sums[1:])]
    gaps.append((modulus+sums[0][0]-sums[-1][0],sums[-1][1],sums[0][1]))
    minimum=min(gaps)
    return {'windows':n,'stride':stride,'summands':h,'binary_length':length,
        'distinct_sums':len(sums),'minimum_circular_bin_gap':minimum[0],
        'closest_index_multisets':[minimum[1],minimum[2]]}


def check_power_sum_boundary():
    cases=0
    for base in range(2,7):
        for h in range(1,base+1):
            seen={}
            for indices in combinations_with_replacement(range(6),h):
                value=sum(base**i for i in indices)
                assert value not in seen or seen[value]==indices
                seen[value]=indices
                cases+=1
        assert base*1+base**2==(base+1)*base
    return cases


def overlapping_packing(low,high,scale,stride):
    base,length,q,r=16,16,32,3
    modulus=base**length
    blocks=[block(low,high,scale,base**(stride*i),base,length) for i in range(r)]
    residues=sorted((sum(c*w for c,w in zip(coeffs,blocks))%modulus,coeffs)
        for coeffs in product(range(q),repeat=r))
    gaps=[(y[0]-x[0],x[1],y[1]) for x,y in zip(residues,residues[1:])]
    gaps.append((modulus+residues[0][0]-residues[-1][0],residues[-1][1],residues[0][1]))
    minimum=min(gaps)
    # Exact one-step boundary identity, including all carries.
    n=0
    left=base**stride*blocks[0]-blocks[1]
    initial=block(low,high,scale,base**n,base,stride)
    ending=block(low,high,scale,base**(n+length),base,stride)
    assert left==modulus*initial-ending
    return {'base':base,'block_length':length,'coefficient_range':q,'blocks':r,
        'stride':stride,'source_span':length+(r-1)*stride,
        'distinct_residues':len({x for x,_ in residues}),
        'coefficient_tuples':q**r,'minimum_circular_bin_gap':minimum[0],
        'closest_coefficient_tuples':[minimum[1],minimum[2]],
        'short_gap_witness_residue':ending}


def bbp_r(k):
    return Fraction(4,8*k+1)-Fraction(2,8*k+4)-Fraction(1,8*k+5)-Fraction(1,8*k+6)


def bbp_check():
    # Exact rational partial fractions and positivity identity used in the paper.
    for k in range(101):
        numerator=120*k*k+151*k+47
        denominator=(2*k+1)*(4*k+3)*(8*k+1)*(8*k+5)
        assert bbp_r(k)==Fraction(numerator,denominator)
        if k:
            assert 0<bbp_r(k)<Fraction(1,k*k)
    # Exact recurrence and tail splitting for a finite BBP sum.
    truncation=40
    total=sum((bbp_r(k)/16**k for k in range(truncation+1)),Fraction(0))
    y=Fraction(0)
    for n in range(20):
        if n==0:
            y=bbp_r(0)
        else:
            y=16*y+bbp_r(n)
        tail=sum((bbp_r(k)/16**(k-n) for k in range(n+1,truncation+1)),Fraction(0))
        assert 16**n*total==y+tail
    return {'rational_identity_cases':101,'finite_recurrence_cases':20,
        'finite_truncation':truncation}


def main():
    low,high,scale,certificate=pi_interval()
    hexdigits=radix_word(low,high,scale,[16]*1024)
    hextext=''.join('0123456789abcdef'[d] for _,d in hexdigits)
    assert hextext.startswith('243f6a8885a308d313198a2e03707344')
    binary=radix_word(low,high,scale,[2]*2048)
    binarytext=''.join(str(d) for _,d in binary)
    certificate.update({'lower_numerator_hex':hex(low),'upper_numerator_hex':hex(high),
        'denominator_power_of_two':scale.bit_length()-1,
        'pi_hex_1024_sha256':hashlib.sha256(hextext.encode()).hexdigest(),
        'pi_binary_2048_sha256':hashlib.sha256(binarytext.encode()).hexdigest()})
    (ROOT/'checks'/'pi_hex_1024.txt').write_text(hextext+'\n')
    (ROOT/'checks'/'pi_binary_2048.txt').write_text(binarytext+'\n')
    additive=[additive_statistics(low,high,scale,n,length)
        for n in [64,128,256] for length in [2,4,6,8,12]]
    radix=[]
    for n in [128,256,512]:
        schedules={'constant_binary':[2]*n,'alternating_2_3':[2+i%2 for i in range(n)],
            'thue_morse_2_3':[2+(i.bit_count()%2) for i in range(n)]}
        for label,bases in schedules.items():
            word=radix_word(low,high,scale,bases)
            radix.append({'schedule':label,'length':n,'longest_labelled_repeat':longest_repeat(word),
                'distinct_labelled_8_blocks':len({tuple(word[i:i+8]) for i in range(n-7)})})
    smooth_rows=[]
    for logH in [8,16,24,32]:
        units=smooth([2,3],1<<logH)
        length=20
        modulus=16**length
        codes=[block(low,high,scale,u,16,length) for u in units]
        assert len(codes)==len(set(codes))
        sorted_codes=sorted(codes)
        gaps=[y-x for x,y in zip(sorted_codes,sorted_codes[1:])]
        gaps.append(modulus+sorted_codes[0]-sorted_codes[-1])
        smooth_rows.append({'log2_H':logH,'smooth_points':len(units),
            'hex_resolution':length,'minimum_circular_bin_gap':min(gaps)})
    results={'scope':'Exact finite illustrations; no asymptotic threshold or normality is verified.',
        'pi_certificate':certificate,'additive':additive,'varying_radices':radix,
        'smooth_orbits':smooth_rows,'bbp':bbp_check(),
        'binary_h_sums':[binary_h_sum_statistics(low,high,scale,*args)
            for args in [(128,1,2),(64,2,3),(32,3,4)]],
        'power_sum_boundary_cases':check_power_sum_boundary(),
        'overlapping_packing':[overlapping_packing(low,high,scale,d) for d in [1,2,16]]}
    (ROOT/'checks'/'results.json').write_text(json.dumps(results,indent=2)+'\n')
    # Machine-generated table rows imported by LaTeX.
    lines=[]
    for row in additive:
        if row['starts']==128:
            lines.append(f"{row['hex_block_length']} & {row['multisets']:,} & "
                f"{row['distinct_pair_sums_mod_16_to_length']:,} & "
                f"{row['excess_energy']:,} \\\\")
    (ROOT/'checks'/'additive_table.tex').write_text('\n'.join(lines)+'\n')
    lines=[f"{r['schedule'].replace('_', ' ')} & {r['length']} & {r['longest_labelled_repeat']} & {r['distinct_labelled_8_blocks']} \\\\" for r in radix]
    (ROOT/'checks'/'radix_table.tex').write_text('\n'.join(lines)+'\n')
    lines=[f"{r['windows']} & {r['stride']} & {r['summands']} & {r['distinct_sums']:,} & {r['minimum_circular_bin_gap']:,} \\\\" for r in results['binary_h_sums']]
    (ROOT/'checks'/'binary_sums_table.tex').write_text('\n'.join(lines)+'\n')
    lines=[f"{r['stride']} & {r['source_span']} & {r['distinct_residues']:,} & {r['minimum_circular_bin_gap']:,} \\\\" for r in results['overlapping_packing']]
    (ROOT/'checks'/'overlap_table.tex').write_text('\n'.join(lines)+'\n')
    print(json.dumps({'pi_places':8192,'additive_rows':len(additive),'radix_rows':len(radix),
        'smooth_rows':len(smooth_rows),'bbp':results['bbp'],
        'n128_additive':[r for r in additive if r['starts']==128]},indent=2))


if __name__=='__main__':
    main()
