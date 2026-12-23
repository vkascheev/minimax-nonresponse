from fractions import Fraction as F
import json
from grouped import grouped,labelled
from exact_game import solve

def test():
    counter=0
    examples=[]
    err=0
    for sizes in [(1,1),(2,1),(2,2),(1,1,1),(2,1,1),(3,2)]:
        for name,target in [('linear',lambda k:sum((3*g-2)*v for g,v in enumerate(k))),
                  ('nonlinear',lambda k:k[0]*k[1]+sum(k)**2),
                  ('sum',sum)]:
            for i,caps in enumerate([lambda k,g,b:F(2,5),lambda k,g,b:F(g+1,4),
                             lambda k,g,b:F((sum(k)+2*b+g)%5,4)]):
                for delta in [F(0),F(1,2),F(1),F(3,2)]:
                    r=grouped(sizes,target,caps,delta)
                    v=labelled(sizes,target,caps,delta)
                    assert abs(v-r)<1e-7 and -1e-8<=r<=1+1e-8
                    if name=='sum' and i==0:
                        assert abs(r-float(F(solve(sum(sizes),1+int(2*delta),F(2,5))['risk'])))<1e-7
                    if sizes==(3,2) and delta==1 and i==1:
                        examples.append((name,r,v))
                    err=max(err,abs(v-r))
                    counter+=1
    return dict(comparisons=counter,max_gap=err,examples=examples)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    print(json.dumps(test(),indent=2))
