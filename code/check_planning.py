from exact_game import solve
from check_certificate import verify
from planning import allowed_cap,coverage,interp
from fractions import Fraction as F
import json

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    count=inverse=0
    for n in range(1,13):
        for h in range(1,n+2):
            for p in map(F,['0','1/1000','1/20','1/7','1/3','17/49','1/2','7/12','2/3','13/14','1']):
                cert=solve(n,h,p)
                verify(cert)
                g=1-F(cert['risk'])
                l,u=coverage(n,h,p)
                a,b=coverage(n,h,p,True)
                assert a<=l<=g<=u<=b and b-a<=p
                if p*n<=h:assert l==u
                count+=1
            if n>=2*h:
                for goal in [F(6,11),F(9,10),F(19,20),F(1)]:
                    cap=allowed_cap(n,h,goal)
                    assert cap*n<h and 1-F(solve(n,h,cap)['risk'])==goal
                    inverse+=1
    print(json.dumps(dict(games=count,inverse=inverse),indent=2))
