from itertools import product,combinations_with_replacement as cwr
from math import comb,prod
import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from functools import lru_cache
from e27_56lp2 import V,F,target as ref
@lru_cache(None)
def problem(idx):
    dims=tuple(a-b for a,b in zip(idx,(0,)+idx))
    N=len(dims)
    T=lambda n:[x for x in product(*[range(k+1)for k in dims]) if sum(x)==n]
    X=T(4);m=len(X)
    pairs=[(i,j) for i in range(m) for j in range(i,m)]
    A=[];b=[];n=m+len(pairs)
    def add(row,r=0):
        A.append(row);b.append(r)
    for top in T(3):
        for sig in (0,1):
            add({i:prod(comb(d-x if sig else x,k)for x,k,d in zip(v,top,dims))for i,v in enumerate(X)},prod(comb(d,k)for d,k in zip(dims,top)))
    ij={(i,j):m+k for k,(i,j) in enumerate(pairs)}
    for i,v in enumerate(X):
        for k,d in enumerate(dims):
            for t in (0,1):
                row={i:-d}
                row.update({ij[min(i,j),max(i,j)]:d-x[k] if t else x[k] for j,x in enumerate(X)})
                add(row)
    ii,jj,tt=zip(*((i,j,t)for i,row in enumerate(A)for j,t in row.items() if t))
    mat=sparse.csr_matrix((tt,(ii,jj)),shape=(len(A),n))
    top=np.zeros((9,n+1),int)
    for k,x in enumerate(idx):
        count=[sum(r[:k+1])for r in X]
        top[x]=[2*j for j in count]+[count[i]+count[j] for i,j in pairs]+[x]
    wt=np.array([3]*m+[4 if i==j else 8 for i,j in pairs])
    base=[X.index(tuple(((x>>lo)&((1<<(hi-lo))-1)).bit_count()for lo,hi in zip((0,)+idx,idx))) for x in F]
    return mat,np.array(b),top,wt,base,dims,X,pairs

def run(p,full=False):
    mat,b,top,wt,base,dims,X,pairs=problem(tuple(sorted(set(p))))
    data=np.prod(np.maximum(0,top[list(p)]-np.arange(8)[:,None]),axis=0)
    goal=7*sum(data[i] for i in base)+56*data[-1]
    if goal==0:assert sum(data)==0;return
    c=wt*data[:-1];active=np.append(np.arange(len(X)),len(X)+np.flatnonzero(c[len(X):]))
    ans=linprog(-c[active],A_ub=mat[:,active],b_ub=b,method='highs-ds')
    assert ans.success
    if full:return ans,active,c,goal
    if -ans.fun>goal+1e-6:return (-ans.fun-goal,goal)
if __name__=='__main__':
    import sys,random
    pfx=[p for p in cwr(range(1,9),8) if p[-1]==8]
    print('count',len(pfx),flush=True)
    random.Random(2).shuffle(pfx)
    out=open('work/e27_56agg.txt','w')
    for k,p in enumerate(pfx):
        r=run(p)
        if r: print('bad',''.join(map(str,p)),r[0],r[1],file=out,flush=True)
        if k%100==0:print(k,file=out,flush=True)
    out.close()
