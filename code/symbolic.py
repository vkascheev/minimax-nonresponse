"""Symbolic verification on whole intervals for N=5,h=2 and N=3,h=1.
Choose a candidate basis by an exact probe. Use polynomial signs on the
whole interval for the actual proof, including endpoints."""
import sympy as sp
from itertools import combinations
from exact_game import solve
from fractions import Fraction as F
p=sp.Symbol('p')
def col(s,n):
    if type(s)==int:return sp.eye(n+1)[:,s+1]
    return sp.Matrix([1]+[(int(i in s)*(max(s)-i-p*(n-i))+
               int(n-i in s)*(n-i-min(s)-p*(n-i))) for i in range(n)])
def reward(s):return 0 if type(s)==int else len(s)
def check(n,h,probe):
    basis=solve(n,h,F(probe),True)['basis']
    A=sp.Matrix.hstack(*[col(s,n) for s in basis])
    adj=A.adjugate(method='domain-ge')
    d=sp.factor(A.det(method='domain-ge'))
    at=d.subs(p,sp.Rational(probe))
    if at<0: d=-d; adj=-adj
    y=sp.Matrix([[reward(s) for s in basis]])*adj
    cond=list(adj[:,0])+list(y[0,1:])
    for size in range(1,n//h+2):
        for s in combinations(range(n+1),size):
            if all(b-a>=h for a,b in zip(s,s[1:])):
                cond.append((y*col(s,n))[0]-d*size)
    return d, [sp.factor(poly) for poly in cond],sp.factor(1-d/y[0]),basis
def nonnegative(expr,left,right,strict):
    if expr==0:
        if strict:raise ArithmeticError("identically zero determinant")
        return
    if not expr.has(p):
        if expr<0:raise ArithmeticError("negative constant")
        return
    roots=[a for a in sp.Poly(expr,p).real_roots() if a>left and a<right]
    if strict and roots:raise ArithmeticError("interior pole")
    bounds=[left]+sorted(set(roots))+[right]
    for l,r in zip(bounds,bounds[1:]):
        if not (sp.simplify(expr.subs(p,(l+r)/2))>0):
            raise ArithmeticError((expr,l,r))

def prove(n,h,points,probes):
    print('N =',n,'h =',h)
    last=None
    for l,r,t in zip(points,points[1:],probes):
        d,cond,risk,basis=check(n,h,t)
        nonnegative(d,l,r,True)
        for c in cond:nonnegative(c,l,r,False)
        if last is not None and sp.simplify((last-risk).subs(p,l))!=0:
            raise ArithmeticError('discontinuity')
        print('  ',l,'< p <',r,':',risk,'; basis',basis)
        last=risk
    if len(probes)+1!=len(points) or points[0]!=0 or points[-1]!=1:raise ValueError

if __name__=='__main__':
    Q=sp.Rational
    prove(5,2,[0,Q(2,5),(15-sp.sqrt(65))/16,Q(1,2),Q(2,3),Q(4,5),(3+sp.sqrt(249))/20,1],
          ['1/5','5/12','9/20','3/5','7/10','9/10','19/20'])
    prove(3,1,[0,Q(1,3),Q(1,2),Q(2,3),Q(5,6),1],
          ['1/5','2/5','3/5','7/10','9/10'])
