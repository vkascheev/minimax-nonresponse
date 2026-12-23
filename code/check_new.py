"""Exact checks for the sharp boundary, finite transfer and deterministic rule."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import ceil
import sys, json, sympy as sy
from transfer import transfer,verify_mixture
from exact_game import solve
from minimax_check import formula
from check_certificate import verify

def boundary():
    x,y=sy.symbols("x y")
    s=x+y
    A,B,C=(1+x)*(2+x),(2+x)*(2+y),(1+y)*(2+y)
    assert sy.expand((2+s)*(A+B+C)-11*(x*A+y*C)
        -(2+s)*(10*s*(1-s)+8*(1-2*x)*(1-2*y)))==0
    vals=[(1-F(h,n)*formula(n,h),n,h) for n in range(2,201) for h in range(1,n//2+1)]
    peak,nmax,hmax=max(vals)
    assert peak<F(6,11)
    # At N=3h-2 the simplified rational expression needs h even.
    for h in range(2,1002):
        n=3*h-2
        a,b=F((h-2)//2,h),F((h-1)//2,h)
        A,B,C=(1+a)*(2+a),(2+a)*(2+b),(1+b)*(2+b)
        hit=1-F(h,n)*formula(n,h)
        assert hit==F(1,2)+(a*A+b*C)/(2*(2+a+b)*(A+B+C))
        assert (hit==F(6*h-4,11*h-6))==(h%2==0)
        assert hit<F(6,11)
    z={str(t):str(1-F(t,3*t-2)*formula(3*t-2,t)) for t in (2,10,100,1000,10**6)}
    return {'cases':len(vals),'sharp_family_parity_checks':1000,'max_grid':[str(peak),nmax,hmax],'sharp_family_by_h':z}

def bounded_transfer():
    stats=Counter()
    grid=[(1,1),(2,1),(3,2),(4,1),(5,2),(7,3),(8,2),(9,1),(11,3),(13,4),(14,7)]
    for p in map(F,['1/50','1/5','1/3','2/5','1/2','3/5','5/7','9/10','1']):
        sols=[solve(n,h,p) for n,h in grid]
        for cert in sols:
            verify(cert,brute=cert['N']<=8)
            D=F(cert['N'],cert['h'])
            L=F(cert['L'])
            t=p*D
            j=int(t)
            interp=(1-(t-j))/(j+1)+(t-j)/(j+2)
            assert ((1/L==interp)==(D.denominator==1 and (t<1 or p.numerator==1)))
            # Verify the independent-summand comparison, with exact square roots.
            b=int(1/p)
            assert sy.simplify(D/L-(b*sy.sqrt(p)+sy.sqrt(1-b*p))**2)<0
            stats['exact_source_games']+=1
            for dest in sols:
                n,h=dest['N'],dest['h']
                mix=transfer(cert,n,h)
                value=verify_mixture(n,h,p,mix)
                assert F(n-1,h)/(D+2/p-1)*L<=value<=F(dest['L'])
                stats['transfers']+=1
                if F(n-1,h)>D+2/p-1:stats['expansions']+=1
    return dict(stats)

def det():
    stats=Counter()
    for n in range(1,10):
        for x in range(1<<n):
            vulnerable=0
            for i in range(0,n-1,2):
                different=((x>>i)^(x>>(i+1)))&1
                vulnerable|=1<<(i+1-different)
            if n%2:vulnerable|=x & (1<<(n-1))
            assert vulnerable.bit_count()<=ceil(n/2)
            for mask in range(1<<n):
                stats['labelled_pairs']+=1
                est=x&~mask
                for i in range(0,n-1,2):
                    block=(mask>>i)&3
                    if block==1:est|=((est>>(i+1))&1)<<i
                    if block==2:est|=(1-((est>>i)&1))<<(i+1)
                if not mask&vulnerable: assert est==x
                if mask.bit_count()==1:
                    assert (est.bit_count()!=x.bit_count())==bool(mask&vulnerable)
    return dict(stats)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    result=dict(boundary=boundary())
    if '--boundary' not in sys.argv:result.update(transfer=bounded_transfer(),det=det())
    print(json.dumps(result,indent=2))
