"""Independent finite game LP, unit weights, with arbitrary dependence and rate.

Python 3.10+, NumPy and SciPy. Only floating-point checks. See the accompanying
proofs for the reduction, analytic candidate formulas and definitions.
"""
from fractions import Fraction as F
from functools import lru_cache
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
import numpy as np

def plateau(n,h):
    m,r=divmod(n,h)
    return F(m*h,m*h+r//2),F(m,m+1)

def two(n,h,rho):
    """Proposed analytic value for h <= n < 2h and any rate in [0,1]."""
    assert h<=n<2*h and 0<=rho<=1
    rho=F(rho)
    a=(n+h)//2
    b=n+h-a
    if rho*b<=h:return rho*F(a*b,h*(a+b))
    if rho*a>=h:return F(1,2)
    p=rho*a/h
    lam=rho*b-h
    return p*(2-lam)/(2*(1+p-lam))

@lru_cache(maxsize=12)
def template(n,h):
    assert 1<=h<=n
    cols=[]
    count=0
    group={k:[] for k in range(n+1)}
    for t in range(n+1):
        for z in range(n+1-t):
            cols.append((count,t))
            for d in range(t+1):
                group[z+d].append((count,d,t-d))
                count+=1
    a=[]; b=[]; v=[]; slope=[]
    row=0
    for k,items in group.items():
        for col,d,f in items:
            a.extend([row,row+1])
            b.extend([col,col])
            v.extend([d,f])
            slope.extend([k,n-k])
        row+=2
    for i,(first,t) in enumerate(cols):
        for start in range(max(t-h+2,1)):
            for d in range(start,min(t+1,start+h)):
                a.append(row);b.append(first+d);v.append(1);slope.append(0)
            a.append(row);b.append(count+i);v.append(-1);slope.append(0)
            row+=1
    c=np.r_[np.zeros(count),np.ones(len(cols))]
    return c,np.asarray(a),np.asarray(b),np.asarray(v),np.asarray(slope),row

def game(n,h,rho):
    assert 0<=rho<=1
    c,a,b,v,slope,rows=template(n,h)
    mat=coo_matrix((v-float(rho)*slope,(a,b)),shape=(rows,len(c))).tocsr()
    result=linprog(c,A_ub=mat,b_ub=np.zeros(rows),A_eq=(1-c)[None,:],b_eq=[1.],
                   bounds=(0,None),method='highs',
                   options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    if not result.success:raise ArithmeticError(result.message)
    return 1-result.fun
