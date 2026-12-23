"""Unit-weight planning and bounds, standard library only.

python planning.py 952 113 1/20 --goal 19/20
The result is about worst-case coverage; probabilities are exact fractions.
Large N/h can make the exact coefficient expensive. Use --bounds-only
for constant-operation (not constant bit cost) bounds from section 12.
"""
from fractions import Fraction as F
from math import ceil
import json,argparse

def rate(value):
    if isinstance(value,float):
        raise TypeError('use int, string or Fraction, not float')
    v=F(value)
    if not 0<=v<=1:raise ValueError('probability outside [0,1]')
    return v

def interp(x):
    j=int(x)
    return (1-(x-j))/(j+1)+(x-j)/(j+2)

def coefficient(n,h):
    """Proposition 4, integer grid and unnormalized weights."""
    if not 1<=h<=n:raise ValueError('require 1<=h<=n')
    m,r=divmod(n,h)
    a=r//2
    w=total=F(1)
    for k in range(a,a+m*h,h):
        w*=F(n-k,k+h)
        total+=w
    return (n-(a+(r-a)*w)/total)/(2*h)

def allowed_cap(n,h,goal):
    gamma=rate(goal)
    if not (n>=1 and h>=1):raise ValueError('positive N and h required')
    if h>n:return F(1)
    if n<2*h or gamma<F(6,11):
        raise ValueError('inverse formula here requires N>=2h and goal>=6/11')
    return (1-gamma)/coefficient(n,h)

def coverage(n,h,p,bounds_only=False):
    p=rate(p)
    if not(n>=1 and h>=1):raise ValueError('positive N and h required')
    if h>n or not p:return F(1),F(1)
    m,r=divmod(n,h)
    if p>=F(m*h,m*h+r//2):return F(1,m+1),F(1,m+1)
    t=p*n/h
    lo=interp(t)
    hi=interp(F(m,ceil(1/p)))
    if not bounds_only:
        C=coefficient(n,h)
        lo=max(lo,1-p*C)
        hi=min(hi,1-min(p,F(h,n))*C)
    return lo,hi

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('N',type=int)
    a.add_argument('h',type=int)
    a.add_argument('rho')
    a.add_argument('--goal')
    a.add_argument('--bounds-only',action='store_true')
    args=a.parse_args()
    if args.goal and args.bounds_only:a.error('--goal requires the exact coefficient')
    l,u=coverage(args.N,args.h,args.rho,args.bounds_only)
    result={'coverage_lower':str(l),'coverage_upper':str(u),'exact':l==u,
            'coverage_percent_approx':[float(100*l),float(100*u)]}
    if args.goal:
        cap=allowed_cap(args.N,args.h,args.goal)
        result.update(goal=args.goal,max_individual_cap=str(cap),
                      max_individual_cap_percent_approx=float(100*cap))
    print(json.dumps(result,indent=2))
