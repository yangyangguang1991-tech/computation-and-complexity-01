"""Probe the next family's subset kernel by direct Fourier transformation.
The scope is finite and the output is not an impossibility result for algorithms.
"""
from math import comb,prod
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import sys,json

def C(n,a):return comb(n,a) if 0<=a<=n else 0
@lru_cache(None)
def K(N,j,t):
    return sum((-1)**i*C(N-t,i)*C(N+t,j-i) for i in range(j+1))
@lru_cache(None)
def value(N,d,k):
    # monic direction at the first level, descending in k
    if k==0:return [F(1)]*(N+1)
    if k==N:
        j=N-d+1
        return [F(t**(d-1)*prod(t+1-j+2*i for i in range(j))) for t in range(N+1)]
    if d==1:
        return [F(K(N,k,t)*prod(range(1,k+1)),2**k) for t in range(N+1)]
    a=value(N,d,k+1)
    b=value(N-1,d-1,k)
    row=[(t*a[t]+(N*N-t*t)*b[t])/N for t in range(N)]+[a[N]]
    u=row.copy()
    for i in range(1,k+1):u=[(y-x)/i for x,y in zip(u,u[1:])]
    assert len(set(u))==1 and u[0]>0
    return [x/u[0] for x in row]
def masses(N,d,k):
    v=value(N,d,k)
    n=2*N
    out={}
    for b in range(k%2,k+1,2):
        z=sum(C(n,N-t)*v[t]*K(N,b,t)*(2 if t else 1) for t in range(N+1))
        out[b]=z/(2**n*v[N])
    assert sum(out.values())==1
    return out
def probe(N,d,k):
    n=2*N
    p=k-1
    q=n-k
    prob=masses(N,d,k)
    hmass=[F(0)]*k
    for a,pa in prob.items():
        for b,pb in prob.items():
            if a==b==k:continue
            factor=pa*pb/C(n,b)
            for i in range(min(a,b)+1):
                h=(a+b)//2-i
                hmass[h]+=factor*(C(a,i)*C(n-a,b-i))
    v=[y/(C(p,h)*C(q,h)) for h,y in enumerate(hmass)]
    dc=[]
    row=v[::-1]
    while row:
        dc.append(row[0])
        row=[y-x for x,y in zip(row,row[1:])]
    eig=[sum((-1)**i*C(l,i)*sum(C(p-l,j)*C(q-l,j)*v[i+j] for j in range(p-l+1))
               for i in range(l+1)) for l in range(1,p+1)]
    return [min(prob.values()),max(dc[1:]),max(eig),eig.index(max(eig))+1]
def test(limit):
    out=[]
    for d in range(2,6):
        bad=[[],[],[]]
        count=0
        for N in range(d,limit+1):
            for k in range(2,N+1):
                mn,md,me,i=probe(N,d,k)
                count+=1
                for ix,v in enumerate([-mn,md,me]):
                    if v>0:bad[ix].append([N,k,str(abs(v)),i if ix==2 else 0])
        rec=dict(d=d,count=count,failures=[len(x) for x in bad],
                 first_failures=[x[:2] for x in bad])
        print(rec,flush=True)
        out.append(rec)
    return out
if __name__=='__main__':
    limit=int(sys.argv[1]) if len(sys.argv)>1 else 20
    Path(__file__).with_suffix('.json').write_text(json.dumps(dict(limit=limit,results=test(limit)),indent=2)+'\n',encoding='utf8')
