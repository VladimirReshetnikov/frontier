#!/usr/bin/env python3
"""Exact finite certificates for the two-template obstruction.

No symbolic package, floating-point arithmetic, or facts about pi are used.
The six shift-polynomial families are from Yu, arXiv:2612.11441, section 5.4.
The second check establishes minimality among all rational shift certificates
P(1)=0 annihilating deg(P)+1 consecutive windows, for this 14-letter witness.
"""
from fractions import Fraction
from itertools import product
import json

FAMILIES = ((1,0),(2,0),(3,0),(1,2),(1,4),(6,0))
WITNESS = tuple(map(int,'00100110100101'))

def relation(word, h1, h2, a):
    g=h1+h2
    return all(word[a+j+g]+word[a+j+h1] == word[a+j+h2]+word[a+j]
               for j in range(g+1))

def has_suffix_certificate(word):
    for h1,h2 in FAMILIES:
        g=h1+h2
        if 2*g+1<=len(word) and relation(word,h1,h2,len(word)-2*g-1):
            return True
    return False

def determinant(matrix):
    a=[[Fraction(x) for x in row] for row in matrix]
    n=len(a)
    ans=Fraction(1)
    for j in range(n):
        pivot=next((i for i in range(j,n) if a[i][j]),None)
        if pivot is None:return Fraction(0)
        if pivot!=j:
            a[pivot],a[j]=a[j],a[pivot]
            ans=-ans
        v=a[j][j]
        ans*=v
        for i in range(j+1,n):
            ratio=a[i][j]/v
            for k in range(j+1,n):a[i][k]-=ratio*a[j][k]
            a[i][j]=0
    return ans

def main():
    survivors=[()]
    counts=[1]
    for length in range(1,16):
        survivors=[w+(c,) for w in survivors for c in (0,1)
                   if not has_suffix_certificate(w+(c,))]
        counts.append(len(survivors))
    assert counts==[1,2,4,6,10,14,20,20,22,24,30,24,24,16,8,0]
    checked=0
    for w in product((0,1),repeat=15):
        assert any(relation(w,h1,h2,a) for h1,h2 in FAMILIES
                   for a in range(15-2*(h1+h2)))
        checked+=1
    minors=[]
    for g in range(1,7):
        for start in range(14-2*g):
            A=[[WITNESS[start+j+k+1]-WITNESS[start+j+k]
                for k in range(g)] for j in range(g+1)]
            found=False
            for omit in range(g+1):
                det=determinant([row for j,row in enumerate(A) if j!=omit])
                if det:
                    assert det.denominator==1
                    minors.append({'degree':g,'start':start,'omitted_row':omit,
                                   'determinant':int(det)})
                    found=True
                    break
            assert found,(g,start)
    assert len(minors)==42
    print(json.dumps({'binary_words_checked':checked,'survivor_counts':counts,
                      'minimality_witness':''.join(map(str,WITNESS)),
                      'nonzero_minors':minors},indent=2))

if __name__=='__main__':main()
