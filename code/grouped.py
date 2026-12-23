"""Small grouped examples. Numeric LP only. Exact decisions about target
spacing require exact targets and tolerances (integers or Fraction).
caps(k,g,b) is a probability, g zero-based, b the true bit in that group.
Use separate, labelled code to validate. Python 3.10+, NumPy and SciPy.
"""
from itertools import product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

def lp(objective, entries, rows, eq):
    i,j,v=zip(*entries)
    v=np.array(v,dtype=float)
    A=coo_matrix((v,(i,j)),shape=(rows,len(objective))).tocsr()
    answer=linprog(objective,A_ub=A,b_ub=np.zeros(rows),A_eq=eq[None,:],
                   b_eq=np.ones(1),bounds=(0,None),method='highs')
    if not answer.success: raise RuntimeError(answer.message)
    return answer

def grouped(sizes,target,caps,delta):
    if not sizes or any(n<=0 for n in sizes) or delta<0:raise ValueError('bad input')
    d=len(sizes)
    states=list(product(*(range(n+1) for n in sizes)))
    index={k:i for i,k in enumerate(states)}
    for k in states:
        for g,b in product(range(d), range(2)):
            if not 0<=caps(k,g,b)<=1:raise ValueError('bad cap')
    boxlist=list(product(*[[(a,b) for a in range(n+1) for b in range(a,n+1)] for n in sizes]))
    rows=2*d*len(states)
    col=len(boxlist)
    entries=[]
    for boxcol,box in enumerate(boxlist):
        members=sorted(product(*(range(a,b+1) for a,b in box)),key=target)
        for k in members:
            for g,((a,b),n,count) in enumerate(zip(box,sizes,k)):
                row=2*(d*index[k]+g)
                entries.append((row,col,b-count-caps(k,g,0)*(n-count)))
                entries.append((row+1,col,count-a-caps(k,g,1)*count))
            col+=1
        start=col-len(members)
        for i,key in enumerate(members):
            entries.append((rows,boxcol,-1))
            for j in range(i,len(members)):
                if target(members[j])-target(key)>2*delta: break
                entries.append((rows,start+j,1))
            rows+=1
    eq=np.r_[np.ones(len(boxlist)),np.zeros(col-len(boxlist))]
    res=lp(eq-1,entries,rows,eq)
    return 1+1/res.fun

def labelled(sizes,target,caps,delta):
    # Independent observation LP. States and masks are bit strings.
    groups=[g for g,n in enumerate(sizes) for _ in range(n)]
    n=len(groups)
    vectors=list(product([0,1],repeat=n))
    labels={}
    entries=[]
    col=0
    for ix,x in enumerate(vectors):
        k=tuple(sum(x[i] for i,j in enumerate(groups) if j==g) for g in range(len(sizes)))
        for m in vectors:
            observed=tuple(-1 if missing else bit for bit,missing in zip(x,m))
            labels.setdefault(observed,[]).append((target(k),col))
            for i,g in enumerate(groups):
                entries.append((n*ix+i,col,m[i]-caps(k,g,x[i])))
            col+=1
    rows=n*len(vectors)
    for slot,possible in enumerate(labels.values()):
        for lo in set(t for t,_ in possible):
            for value,j in possible:
                if lo<=value<=lo+2*delta: entries.append((rows,j,1))
            entries.append((rows,col+slot,-1))
            rows+=1
    objective=np.r_[np.zeros(col),np.ones(len(labels))]
    return 1-lp(objective,entries,rows,1-objective).fun
