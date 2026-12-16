#!/usr/bin/env python3
"""Positive-integral evaluation of the fractional Fourier-energy correction.

No oscillatory quadrature and no subtraction of close large moments is used.
The integral is reduced to 1 <= v <= 2 by Q(2v)=Q(v)/(4v^2).
All printed decimals are numerical evaluations, not interval certificates.
The energy normalization is computed independently by the exact half-grid
Parseval formula, with an explicit bound for its omitted infinite sum.

Requires mpmath.  Example: python evaluate_positive_B.py --dps 50
"""
import argparse
import json
import math
import mpmath as mp


def energy_tail_bound(M):
    """Upper bound for sum_{m>=M} Phi(m+1/2)^2, all arithmetic in mp."""
    a = mp.mpf(M) - mp.mpf('0.5')
    rmax = int(mp.ceil(mp.log(mp.pi*a, 2))) + 5
    values = []
    for r in range(1, max(2,rmax)+1):
        # |Phi(x)| <= 2^{r(r-1)/2} / (pi*x)^r.
        val = mp.power(2,r*(r-1)) * a**(1-2*r) / (mp.pi**(2*r)*(2*r-1))
        values.append((val,r))
    return min(values)


def spectral_energy(target_digits):
    tol=mp.power(10,-target_digits-5)
    M=32
    while energy_tail_bound(M)[0] > tol:
        M*=2
    H=int(mp.ceil(mp.log(mp.pi*(M+1),2)))+int(mp.ceil((target_digits+15)*mp.log(10)/mp.log(4)))+5
    result=mp.mpf('0.5')
    truncation_bound=mp.mpf(0)
    for m in range(M):
        x=mp.mpf(m)+mp.mpf('0.5')
        product=mp.mpf(1)
        arg=mp.pi*x
        for h in range(H):
            product*=mp.sin(arg)/arg
            arg/=2
        sq=product*product
        result+=sq
        # The remaining factors are positive, <=1; use 1-sinc(t)<=t^2/6.
        truncation_bound+=sq*(4*mp.pi**2*x*x/9)*mp.power(4,-H)
    tail,r=energy_tail_bound(M)
    return result, {'grid_terms':M,'product_factors':H,'tail_bound':mp.nstr(tail,12),
                    'product_bound':mp.nstr(truncation_bound,12),'bound_power':r}


class PositiveKernel:
    def __init__(self,dps):
        self.dps=dps
        self.E,self.energy_info=spectral_energy(max(18,dps-12))
        # On [1,2], the alternating log-sinh series has ratio < 0.12.
        self.logL_coeff=[(-1)**(m+1)*mp.zeta(2*m)/(m*mp.pi**(2*m)*(mp.power(4,m)-1))
                         for m in range(1,dps+12)]
        self.tol=mp.power(10,-dps-8)
    def logL(self,v):
        u=v*v
        value=mp.mpf(0)
        for c in reversed(self.logL_coeff):
            value=(value+c)*u
        return value
    def Q(self,v):
        logarithm=-2*v-mp.log(3)-mp.log(self.E)+2*self.logL(v)
        arg=2*v
        while True:
            term=mp.exp(-arg)
            if term<self.tol:
                break
            logarithm+=2*mp.log1p(-term)
            arg*=2
        return mp.exp(logarithm)
    def I(self,z):
        z=mp.mpf(z)
        # Sum of Gaussian scale weights; the margin far exceeds the target.
        K=int(mp.ceil(abs(z)+mp.sqrt((self.dps+15)*mp.log(10)/mp.log(2))))+3
        def integrand(v):
            theta=mp.fsum(mp.power(2,-k*k+2*z*k)*v**(-2*k) for k in range(-K,K+1))
            return v**(2*z)*self.Q(v)*theta
        return mp.quad(integrand,[1,mp.mpf('1.25'),mp.mpf('1.5'),mp.mpf('1.75'),2])
    def B(self,z):
        z=mp.mpf(z)
        if z==mp.floor(z):
            return mp.mpf(0)
        return -2*mp.sin(mp.pi*z)*self.I(z)/(mp.pi*mp.power(2,z*(z+1)))


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--dps',type=int,default=50)
    p.add_argument('--output',default='')
    args=p.parse_args()
    mp.mp.dps=args.dps+15
    kernel=PositiveKernel(args.dps)
    records=[]
    for z in ['0','0.125','0.25','0.375','0.5','0.625','0.75','0.875','1','1.5']:
        zmp=mp.mpf(z); iv=kernel.I(zmp); bv=kernel.B(zmp)
        records.append({'z':z,'I':mp.nstr(iv,args.dps-10),'B':mp.nstr(bv,args.dps-10),
                        'anti_periodic_K1':mp.nstr(mp.power(2,zmp)*bv,args.dps-10),
                        'I_divided_by_2_to_z_squared':mp.nstr(iv/mp.power(2,zmp*zmp),args.dps-10)})
    result={'description':'Numerical values; analytic proof is in the paper. Quadrature is not an interval certificate.',
            'energy':mp.nstr(kernel.E,args.dps-10),'energy_error_bounds':kernel.energy_info,
            'values':records}
    data=json.dumps(result,indent=2)
    print(data,flush=True)
    if args.output:
        with open(args.output,'w',encoding='utf-8') as f: f.write(data+'\n')

if __name__=='__main__': main()
