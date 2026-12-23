"""Reproducible checks. Use Python 3.10+ and install NumPy / SciPy."""
from exact_game import solve,rule
from check_certificate import verify
from full_range import two,plateau,game
from minimax_check import formula,labelled
from fractions import Fraction as F
from collections import Counter
import json

def envelope(n,h,rho):
    if not rho:return F(0),True
    t=rho*n/h
    j=int(t);theta=t-j
    a=(1-theta)/rho
    b=theta/rho
    return (1-(1-theta)/(j+1)-theta/(j+2),
            (j==0 or a.denominator==1) and b.denominator==1)

def check_rule(c):
    n,h=c['N'],c['h']
    rho=F(c['rho'])
    if not rho or h>n:return
    L=F(c['L'])
    u=list(map(F,c['prices']))+[F(0)]
    for t in range(n+1):
        for z in range(n-t+1):
            choices=rule(c,z,t)
            assert sum(v for _,v in choices)==1 and all(v>=0 for _,v in choices)
            for d in range(t+1):
                k=z+d
                b=1-(t-d-rho*(n-k))*u[k]-(d-rho*k)*u[n-k]
                # If t<h, returning the midpoint covers everything.
                assert sum(v for m,v in choices if abs(2*k-m)<=h-1)>=b/L

def main():
    if not __debug__:raise ValueError("Use assertions")
    stats=Counter();err=0.; saved=[]
    for n in range(1,16):
        for h in range(1,n+1):
            tau,top=plateau(n,h)
            rates={F(i,12) for i in range(13)}|{F(h,n),tau,(F(h,n)+tau)/2,F(1,37),F(37,53),F(99,100)}
            for v in sorted(rates):
                c=solve(n,h,v)
                r=F(c['risk'])
                verify(c,brute=n<=8)
                stats['exact_certificates']+=1
                if n<=8:stats['exhaustive_or_trivial']+=1
                if n>=2*h and h<v*n and v<tau:stats['in_previously_open_interval']+=1
                if n<=7 and v>0:
                    check_rule(c)
                    stats['all_report_windows']+=1
                if n<=12 and (v*12).denominator==1:
                    q=game(n,h,v)
                    err=max(err,abs(float(r)-q)); assert abs(float(r)-q)<1e-7
                    stats['comparison_count_lp']+=1
                if n<=5 and (v*12).denominator==1:
                    q=labelled(n,h,v)
                    err=max(err,abs(float(r)-q)); assert abs(float(r)-q)<1e-7
                    stats['comparison_labelled_lp']+=1
                if v*n<=h:
                    assert r==v*formula(n,h)
                    stats['old_small_rate']+=1
                assert (v>=tau)==(r==top)
                if n<2*h:
                    assert r==two(n,h,v)
                    stats['old_two_window']+=1
                pred,hit=envelope(n,h,v)
                assert r<=pred and (r==pred)==hit,(n,h,v,r,pred,hit)
                stats['envelope_equality' if hit else 'envelope_strict']+=1
                if n%h==0 and n>=2*h:
                    m=n//h
                    q=m*(1-v)
                    if q<1:
                        pred=1-(1+q)/(m+1+(m-1)*q)
                        assert r<=pred and (r==pred)==(q*(m-1)<=1)
                        stats['terminal_branch_or_strict']+=1
                if v>0:
                    assert len(c['support'])<=n+1
                    stats['largest_pivot_count']=max(stats['largest_pivot_count'],c['pivots'])
                    stats['largest_support']=max(stats['largest_support'],len(c['support']))
    for n,h,v in [(9,3,'5/8'),(11,3,'5/8'),(5,2,'3/5'),(3,1,'2/5'),(7,2,'43/100'),(40,7,'1/2'),(60,8,'3/5'),(100,33,'3/5'),(13,14,'2/3')]:
        c=solve(n,h,v)
        verify(c,brute=n<=13)
        with open('case_%d_%d.json'%(n,h),'w') as f:json.dump(c,f,indent=2)
        saved.append((n,h,v,c['risk']))
    data={'grid_N_max':15,'stats':dict(stats),'max_absolute_LP_error':err,'separate_cases':saved}
    with open('verification.json','w') as f:json.dump(data,f,indent=2)
    print(json.dumps(data,indent=2))
if __name__=='__main__':main()
