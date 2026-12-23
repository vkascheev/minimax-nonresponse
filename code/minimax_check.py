"""Independent labelled adversary LP and rational price checks. No author code."""
from fractions import Fraction as Q
from itertools import product
from math import comb
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
import numpy as np
import json

def labelled(n, h, rho, values=None, delta=None):
    # p[x,m] is a joint probability, z[o] the largest captured mass at observation o.
    # Minimise sum z, i.e. minimise the best achievable Bayes success.
    # Finite minimax: this is the worst miss rate of an optimal randomized rule.
    q=2**n
    triples=[]
    obs={}
    row=0
    for x in range(q):
        for m in range(q):
            j=x*q+m
            obs.setdefault((m,x&~m),[]).append(j)
            for i in range(n):
                triples.append((row+i,j,((m>>i)&1)-float(rho)))
        row+=n
    for i,((m,b),js) in enumerate(obs.items()):
        # A best response covers a contiguous window starting at a compatible value.
        levels={j: ((j//q).bit_count() if values is None else
                   sum(w for a,w in enumerate(values) if (j//q >> a)&1)) for j in js}
        width=h-1 if values is None else 2*delta
        sets={frozenset(j for j in js if v<=levels[j]<=v+width) for v in set(levels.values())}
        for bag in sets:
            if any(bag < other for other in sets):
                continue
            triples.extend((row,j,1) for j in bag)
            triples.append((row,q*q+i,-1))
            row+=1
    a,b,v=zip(*triples)
    mat=coo_matrix((v,(a,b)),shape=(row,q*q+len(obs))).tocsr()
    c=np.r_[np.zeros(q*q),np.ones(len(obs))]
    prob=linprog(c,A_ub=mat,b_ub=np.zeros(row),A_eq=(1-c)[None,:],b_eq=[1.],
                 bounds=(0,None),method='highs',
                 options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert prob.success,prob.message
    return 1-prob.fun

def formula(n,h):
    r=(n%h)//2
    grid=list(range(r,n+1,h))
    W=[Q(1)]
    for i,j in zip(grid,grid[1:]):
        W.append(W[-1]*Q(n-i,j))
    # Two independent representations for the mass at indistinguishable observations
    c=sum(w*(n-i) for i,w in zip(grid[:-1],W))/h/sum(W)
    assert c==(n-(r*W[0]+(n-grid[-1])*W[-1])/sum(W))/(2*h)
    return c

def check_exact(n,h):
    # Rebuild left prices in unscaled integer coordinates and verify constraints.
    # All right-side prices are obtained by complementing a binary population.
    C=formula(n,h)
    a=[Q(0)]*(n+1)
    for k in range((n-h+1)//2):
        left=Q(0) if k<h else Q(1,h)-a[k-h]
        a[k]=(C-k*left)/(n-k)
        a[n-h-k]=Q(1,h)-a[k]
    if (n-h)%2==0:
        a[(n-h)//2]=Q(1,2*h)
    assert min(a)>=0
    for k in range(n+1):
        assert (n-k)*a[k]+k*a[n-k]<=C
    # Write a[i]+a[n-j] >= 1/(j-i) using cross multiplication for speed.
    nums=[f.numerator for f in a]
    den=[f.denominator for f in a]
    for i in range(n-h+1):
        for t in range(n-h-i+1):
            assert (n-i-t)*(nums[i]*den[t]+nums[t]*den[i])>=den[i]*den[t]
    return (n-h+1)*(n-h+2)//2

if __name__=='__main__':
    results=[]
    for n in range(1,7):
        for h in range(1,n+1):
            for rho in [Q(h,n),Q(2*h,3*n)]:
                lp=labelled(n,h,rho)
                r=rho*formula(n,h)
                results.append([n,h,str(rho),float(r),lp,abs(lp-float(r))])
                assert results[-1][-1]<1e-7, results[-1]
    weighted=[]
    for n in range(2,6):
        weights=[100+j for j in range(n)]
        for h in range(1,n+1):
            rho=Q(h,n)
            delta=Q(100*h-1,2)
            totals=[(sum(x),sum(i*j for i,j in zip(x,weights))) for x in product([0,1],repeat=n)]
            assert all(abs(x-y)<=2*delta for i,x in totals for j,y in totals if abs(i-j)<h)
            assert sum(weights[:h])>2*delta
            lp=labelled(n,h,rho,weights,delta)
            r=rho*formula(n,h)
            weighted.append([n,h,float(r),lp,abs(lp-float(r))])
            assert weighted[-1][-1]<1e-7
    args=[(n,h) for n in range(1,101) for h in range(1,n+1)]
    args.extend([(952,113),(723,31),(512,1),(513,2),(600,599),(307,40),(309,40)])
    constraints=sum(check_exact(n,h) for n,h in args)
    n,h=952,113
    C=formula(n,h)
    assert Q(112,1876)+150*(Q(1,1876)-Q(1,1882))<Q(6,100)<Q(113,1882)
    simple=Q(n,2*h*20)
    # Beyond the theorem: the linear extrapolation can fail.
    beyond=labelled(2,1,Q(1))
    report=dict(labelled=len(results),weighted=len(weighted),max_abs_error=max(r[-1] for r in results+weighted),
                rational_cases=len(args),pair_constraints=constraints,C=str(C),
                minimax_coverage_percent=float(100-5*C),simple_coverage_percent=float(100-100*simple),
                improvement_pp=float(100*simple-5*C),rho95_percent=float(5/C),
                beyond_range_N2_h1_rho1_risk=beyond)
    print(json.dumps(report,indent=2))
    with open('minimax_results.json','w') as out:
        json.dump(dict(summary=report,labelled=results,weighted=weighted),out,indent=1)
