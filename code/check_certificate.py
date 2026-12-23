"""Check either side of an exact game certificate, without using the solver.

In the upper check the masks are enumerated by counts. The window recurrence
has no forced endpoints. Optional --brute also checks every separated set.
"""
from fractions import Fraction as F
from itertools import combinations
import json,sys

def ensure(condition,label):
    if not condition: raise ValueError(label)

def verify(cert,brute=False):
    n,h=cert['N'],cert['h']
    p,r=F(cert['rho']),F(cert['risk'])
    ensure(isinstance(n,int) and n>=1 and isinstance(h,int) and h>=1 and 0<=p<=1,'domain')
    if cert.get('trivial'):
        ensure((h>n or p==0) and r==0,'trivial case')
        return True
    L=F(cert['L'])
    ensure(1<=L<=n//h+1 and 1-1/L==r,'risk and normalization')
    total=0
    count=0
    mass=[F(0)]*(n+1)
    ones=[F(0)]*(n+1)
    zeros=[F(0)]*(n+1)
    for seq,w in cert['support']:
        w=F(w)
        ensure(w>0 and seq and seq[0]>=0 and seq[-1]<=n,'chain support')
        ensure(all(isinstance(i,int) for i in seq) and all(b-a>=h for a,b in zip(seq,seq[1:])),'chain spacing')
        total+=w
        count+=len(seq)*w
        for path in [seq,[n-k for k in reversed(seq)]]:
            for i in path:
                mass[i]+=w
                ones[i]+=(i-path[0])*w
                zeros[i]+=(path[-1]-i)*w
    ensure(total==1 and count==L,'chain weights')
    for k in range(n+1):
        ensure(ones[k]<=p*k*mass[k] and zeros[k]<=p*(n-k)*mass[k],'conditional marginal caps')
    u=list(map(F,cert['prices']))+[F(0)]
    ensure(len(u)==n+1 and min(u)>=0,'nonnegative multipliers')
    from math import lcm
    B=lcm(L.denominator,*(z.denominator*p.denominator for z in u))
    cap=int(L*B)
    base=[int((1+p*((n-i)*u[i]+i*u[n-i]))*B) for i in range(n+1)]
    U=[int(z*B) for z in u]
    for a in range(n+1):
        for b in range(a,n+1):
            D=[0]
            for i in range(a,b+1):
                cost=base[i]-(b-i)*U[i]-(i-a)*U[n-i]
                D.append(max(D[-1],cost+D[max(0,i-a+1-h)]))
            ensure(D[-1]<=cap,'window sum')
    if brute:
        for m in range(1,n//h+2):
            for path in combinations(range(n+1),m):
                if any(j-i<h for i,j in zip(path,path[1:])):continue
                q=0
                for k in path:
                    q+=1-(path[-1]-k-p*(n-k))*u[k]-(k-path[0]-p*k)*u[n-k]
                ensure(q<=L,'exhaustive chain test')
    return True

if __name__=='__main__':
    with open(sys.argv[1]) as f:cert=json.load(f)
    verify(cert,'--brute' in sys.argv)
    print('Upper and lower certificates agree exactly. Risk =',cert['risk'])
