"""Exact implementation of the scaling lemma. Standard library only.
Supply a nontrivial certified source, and positive N2,h2 with 1<=h2<=N2.
For tests we replace the phase integral by its exact finite partition.
"""
from fractions import Fraction as F
from collections import defaultdict
from math import floor,ceil

def verify_mixture(n,h,p,mix):
    # Unreflected form. Both signed inequalities are enforced separately.
    if sum(mix.values())!=1: raise ArithmeticError('normalization')
    balances=defaultdict(F)
    for S,w in mix.items():
        if not S or w<0 or S[0]<0 or S[-1]>n or any(
                b-a<h for a,b in zip(S,S[1:])): raise ArithmeticError('bad support')
        for k in S:
            balances[k,0]+=w*(S[-1]-k-p*(n-k))
            balances[k,1]+=w*(k-S[0]-p*k)
    if max(balances.values())>0: raise ArithmeticError('bad marginal budget')
    return sum(len(S)*w for S,w in mix.items())

def transfer(cert,n2,h2):
    n,h=cert['N'],cert['h']
    p=F(cert['rho'])
    if not(0<p<=1 and 1<=h<=n and 1<=h2<=n2):
        raise ValueError('invalid or trivial domain')
    src=defaultdict(F)
    for S,v in cert['support']:
        src[tuple(S)] += F(v)/2
        src[tuple(n-k for k in reversed(S))] += F(v)/2
    L=verify_mixture(n,h,p,src)
    if L!=F(cert['L']):raise ValueError('bad source value')
    scale=F(n2-1,h2)/(F(n,h)+2/p-1)
    pad=1/p-1
    result=defaultdict(F)
    for S,w in src.items():
        intervals=[(scale*(F(k,h)+pad),scale*(F(k,h)+pad+1)) for k in S]
        cuts={F(j,h2) for j in range(h2+1)}
        for lo,hi in intervals:
            cuts.update((lo%1,hi%1))
        cuts=sorted(cuts)
        for left,right in zip(cuts,cuts[1:]):
            u=(left+right)/2
            out=tuple(ceil(h2*(j+u)) for lo,hi in intervals
                      for j in range(ceil(lo-u),ceil(hi-u)))
            if out: result[out]+=w*(right-left)
    z=sum(result.values())
    if z==0:
        if scale!=0:raise ArithmeticError('empty')
        return {(0,): F(1)}
    result={s:w/z for s,w in result.items()}
    val=verify_mixture(n2,h2,p,result)
    if z>1 or val*z!=scale*L: raise ArithmeticError('wrong transferred total')
    return result
