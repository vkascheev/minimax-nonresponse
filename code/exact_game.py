"""Finite all-rate formula for marginally bounded nonresponse.

Pure Python 3.10+. All comparisons and all output certificates are exact.
Use strings for non-integral rates, e.g., python exact_game.py 5 2 3/5.
"""
from fractions import Fraction as F
import json
import argparse

def _check(n,h,rho):
    if not isinstance(n,int) or n<1 or not isinstance(h,int) or h<1:
        raise ValueError("positive integer n,h required")
    if isinstance(rho,float):
        raise TypeError("use a string or Fraction so the requested rate is exact")
    rate=F(rho)
    if not 0<=rate<=1: raise ValueError("rate outside [0,1]")
    return rate

def _col(s,n,P,Q):
    # Slack i is encoded as the integer i, a set as a tuple.
    v=[0]*(n+1)
    if isinstance(s,int):
        v[1+s]=1
    else:
        v[0]=1
        a,b=s[0],s[-1]
        for k in s:
            if k<n: v[k+1]+=Q*(b-k)-P*(n-k)
            if k>0: v[n-k+1]+=Q*(k-a)-P*k
    return v

def _price(n,h,P,Q,y,d):
    # Slack first: mandatory endpoints DP is called with nonnegative prices.
    for k,val in enumerate(y[1:]):
        if val<0: return k
    u=y[1:]+[0]
    base=[d+P*((n-k)*u[k]+k*u[n-k]) for k in range(n+1)]
    best=y[0]
    choice=None
    for k,w in enumerate(base):
        if w>best:best=w; choice=(k,)
    for a in range(n-h+1):
        for b in range(a+h,n+1):
            val=base[a]+base[b]-Q*(b-a)*(u[a]+u[n-b])
            dp=[0]
            for k in range(a+h,b-h+1):
                w=base[k]-Q*((b-k)*u[k]+(k-a)*u[n-k])
                dp.append(max(dp[-1],dp[max(0,len(dp)-h)]+w))
            if val+dp[-1]>best:
                best=val+dp[-1]
                j=len(dp)-1
                selected=[]
                while j>0:
                    if dp[j]==dp[j-1]:j-=1
                    else:
                        selected.append(a+h+j-1)
                        j-=h
                choice=(a,*reversed(selected),b)
    return choice

def _less(v,q,w,r):
    # True iff v/q is lexicographically less than w/r, q,r positive.
    for a,b in zip(v,w):
        if a*r!=b*q:return a*r<b*q
    return False

def solve(n,h,rho,with_basis=False):
    rate=_check(n,h,rho)
    P,Q=rate.numerator,rate.denominator
    if h>n or P==0:
        return {'N':n,'h':h,'rho':str(rate),'risk':'0','trivial':True}
    # B has columns (1,Q*b(S)) and slacks (0,e_i).
    # V=d B^{-1} is integral. Right side (1,eps,...,eps^n), lex order.
    basis=[(0,),*range(n)]
    V=[[int(i==j) for j in range(n+1)] for i in range(n+1)]
    V[1][0]=P*n
    d=1
    it=0
    while True:
        y=[0]*(n+1)
        for s,row in zip(basis,V):
            if isinstance(s,tuple):
                y=[x+len(s)*v for x,v in zip(y,row)]
        entry=_price(n,h,P,Q,y,d)
        if entry is None: break
        col=[(j,a) for j,a in enumerate(_col(entry,n,P,Q)) if a]
        z=[sum(row[j]*a for j,a in col) for row in V]
        r=None
        for i,t in enumerate(z):
            if t>0 and (r is None or _less(V[i],t,V[r],z[r])):r=i
        if r is None:raise ArithmeticError("unbounded direction")
        pivot=z[r]
        for i in range(n+1):
            if i!=r:
                V[i]=[(pivot*x-z[i]*v)//d for x,v in zip(V[i],V[r])]
        d=pivot
        basis[r]=entry
        it+=1
    out={'N':n,'h':h,'rho':str(rate),'L':str(F(y[0],d)),'risk':str(1-F(d,y[0])),
         'support':[[list(s),str(F(row[0],d))] for s,row in zip(basis,V)
                    if isinstance(s,tuple) and row[0]],
         'prices':[str(F(Q*x,d)) for x in y[1:]],'pivots':it}
    if with_basis:out['basis']=basis
    return out

def rule(cert,z,t):
    """Output (twice the reported midpoint, probability) pairs for unit weights.
    z = observed ones, t = number missing. Verify untrusted certificates first.
    """
    n,h=cert['N'],cert['h']
    if not 0<=z<=z+t<=n:raise ValueError("impossible observation")
    if t<h:return [(2*z+t,F(1))]
    if F(cert['rho'])==0:return [(2*z,F(1))] # mask of positive size is null
    rho,L=F(cert['rho']),F(cert['L'])
    u=list(map(F,cert['prices']))+[F(0)]
    dp=[F(0)]
    probs=[]
    for k in range(z,z+t+1):
        charge=(z+t-k-rho*(n-k))*u[k]+(k-z-rho*k)*u[n-k]
        need=max(F(0),(1-charge)/L)
        dp.append(max(dp[-1],need+dp[max(0,len(dp)-h)]))
        probs.append(dp[-1]-dp[-2])
    if dp[-1]>1:raise ArithmeticError("bad certificate")
    probs[0]+=1-dp[-1]
    return [(k+min(z+t,k+h-1),v) for k,v in enumerate(probs,z) if v]

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("N",type=int)
    parser.add_argument("h",type=int)
    parser.add_argument("rho",help="fraction or decimal, e.g., 3/5 or 0.6")
    parser.add_argument("--basis",action="store_true")
    args=parser.parse_args()
    print(json.dumps(solve(args.N,args.h,args.rho,args.basis),indent=2))
