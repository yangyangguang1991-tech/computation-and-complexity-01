"""Power coefficients of H_j(1/u)/P_j(1/u) and scaled weights."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from truncated_probe import *
def series(p,q,n):
    assert q[0]==1
    out=[]
    for i in range(n):
        u=p[i] if i<len(p) else 0
        out.append(u-sum(a*b for a,b in zip(q[1:],out[::-1])))
    return out
def test(k,m,r,n,verbose=False):
    q=row0(m)
    for i in range(r):
        q=nextrow(q,i)
    h=hermite(m,r,k-m) if k>=m else [F(1)]
    edges={}
    for j in range(min(k,m),0,-1):
        p=mul(q[j],q[j])[::2]
        x=(r+j)**2
        u=series((h+[0]*(j+1-len(h)))[::-1],p[::-1],n)
        A=F(at(h,x),at(p,x))
        tmp=sub(scale(p,A),h)
        h=[]
        for t in tmp[:0:-1]:
            h.append(t+(h[-1]*x if h else 0))
        if tmp:assert tmp[0]+x*h[-1]==0
        h=trim(h[::-1])
        edges[j]=h[-1] if len(h)==j else F(0)
    W=prod((r+i)**2 for i in range(m+1,k+1))
    edges={j:e/W for j,e in edges.items()}
    if k>m: edges[m+1]=F(hermite(m,r,k-m)[-1],W)
    return edges
from math import comb
def coeff(N,r):
    k=N-r
    q= row0(N-2)
    q.append([0]+q[-1])
    for i in range(r):q=nextrow(q,i)
    v=q[k]
    v=scale(v,F(1,at(v,N)))
    ps=[]
    ks=[[1],[0,F(1,N)]]
    for j in range(2,k+1):
        h=sub(scale([0]+ks[-1],2),scale(ks[-2],j-1))
        ks.append(scale(h,F(1,2*N-j+1)))
    for j in range(k,-1,-2):
        a=F(v[j],ks[j][-1]) if j<len(v) else 0
        ps.append(a)
        v=sub(v,scale(ks[j],a))
    print(r,ps,[a*4**N/comb(2*N,k-2*i) for i,a in enumerate(ps)])
if __name__=='__main__':
    for N in [6,7,8,10]:
        print('N',N)
        for r in range(N):coeff(N,r)
