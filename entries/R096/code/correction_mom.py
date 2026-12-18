from correction_slope import *
from moment_kernel import beta
from moment_beta import solve
from functools import lru_cache
@lru_cache(None)
def tr(N,k,a,i):
    if i==0:return beta(N,k,a)
    n=2*N;p=k-1
    return F(p,n-1)*((n-a)*tr(N-1,k-1,a-1,i-1)-(p-a)*tr(N-1,k-1,a,i-1))
def mat(N,k,d,cut=None):
    p=k-1
    v=diff(subset(N,k,actual(N,d,k)))
    inds=list(range(d-1,k))
    M=[[tr(N,k,a,i) for i in range(d-1)]+[-C(p,a)*v[a]] for a in inds]
    sol=solve([r.copy() for r in M[:d-1]])
    residual=[sum(x*y for x,y in zip(row,sol))-row[-1] for row in M]
    return sol,residual
if __name__=='__main__':
    for d in [4,5]:
        k=12
        for r in range(6):
            sol,res=mat(k+r,k,d)
            print(d,r,[str(x) for x in sol],any(res))
