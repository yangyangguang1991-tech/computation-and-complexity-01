"""Exact finite checks for the analytic proof with a distinguished position.
No project imports. Work in the integer Hamming weight basis and use Fractions.
"""
from pathlib import Path
from fractions import Fraction as F
from math import comb, prod
from functools import lru_cache
import json,sys,hashlib

def C(n,j):return comb(n,j) if 0<=j<=n else 0
def fall(n,j):return prod(range(n-j+1,n+1))
def gamma(n,j):return F(2**j,fall(n,j))

@lru_cache(None)
def raw(n,j,t):
    # coefficient of z^j in (1+z)^(n/2+t)(1-z)^(n/2-t)
    assert n%2==0 and abs(t)<=n//2
    return sum((-1)**u*C(n//2-t,u)*C(n//2+t,j-u) for u in range(j+1))
def Q(n,j,t):
    return F(raw(n,j,t),C(n,j)*gamma(n,j))

def data(n,k):
    tau=F(4,2**n)
    weights={a:tau*C(n,a) for a in range(k%2,k,2)}
    rho=1-sum(weights.values())
    assert rho>0
    weights[k]=rho
    omega=[F(0)]*k
    # Distances of two independent uniform subsets with the given sizes.
    for a,pa in weights.items():
        for b,pb in weights.items():
            if a==b==k:continue
            for i in range(min(a,b)+1):
                h=(a+b)//2-i
                omega[h]+=pa*pb*F(C(a,i)*C(n-a,b-i),C(n,b))
    assert sum(omega)+rho*rho==1 and min(omega)>=0
    return rho,omega

def eigen(n,k,l,h):
    p=k-1
    v=n-1
    assert 0<=l<=p and 0<=h<=p
    b=sum((-1)**i*C(l,i)*C(p-l,h-i)*C(v-p-l,h-i) for i in range(l+1))
    lam=F(b,C(p,h)*C(v-p,h))
    assert abs(lam)<=1
    return lam

def edges(n,k):
    rho,omega=data(n,k)
    result=[]
    for l in range(k):
        j=k-l
        dim=C(n-1,l)-C(n-1,l-1)
        base=F(4**l*dim*C(n-1-2*l,j-1),C(n-1,k-1)*fall(n,2*l))*gamma(n-2*l,j)**2
        value=base*(1-sum(omega[h]*eigen(n,k,l,h) for h in range(k)))
        assert value>0
        result.append(value)
    assert result[0]==(rho*gamma(n,k))**2
    return result,rho

def check(N):
    n=2*N
    current=None
    testcount=0
    digest=hashlib.sha256()
    for k in range(N,0,-1):
        edge,rho=edges(n,k)
        alpha=[a+b for a,b in zip([0]+edge,edge+[0])]
        if current is not None: assert current==alpha
        def direction(l,t):
            j=k-l
            R=N-l
            v=Q(2*R,j,t)
            if l==0 and j>=2:
                v+=F(4,2**n)*raw(n-2,j-2,t)/(rho*gamma(n,k))
            return v
        # For t=N use the original sum over lower Fourier layers.
        def value(l,t):
            if l==0 and t==N:return 1/(rho*gamma(n,k))
            return direction(l,t)
        for t in range(N+1):
            mass=acc=0
            W=1
            for l in range(k+1):
                if W==0:break
                amount=alpha[l]*W*value(l,t)**2
                mass+=amount
                if l>=2 and l%2==0:acc+=amount
                W*=(N-l)**2-t*t
            assert mass==1
            if k==N:assert acc==int((N-t)%2==0 and t<N)
            testcount+=1
        current=[F(0)]*k
        for l in range(k):
            j=k-l
            R=N-l
            # Interpolate both outgoing directions on the smaller valid radii.
            # The matching leading terms cancel. Nonnegative t suffices by parity.
            def low(t):return (t*value(l,t)+(R**2-t*t)*(value(l+1,t) if t<R else 0))/R
            def high(t):return (value(l,t)-t*value(l+1,t))/R
            target=lambda t: (Q(2*R,j-1,t) if l or j<=2 else
                   Q(n,k-1,t)+F(4,2**n)*raw(n-2,k-3,t)/(data_next*gamma(n,k-1)))
            if l==0 and j>=3:data_next=1-F(4,2**n)*sum(C(n,a) for a in range((k-1)%2,k-1,2))
            denom=Q(2*R,j-1,R) if l or j<=2 else 1/(data_next*gamma(n,k-1))
            d=low(R)/denom
            assert all(low(t)==d*target(t) for t in range(R))
            current[l]+=edge[l]*d*d
            if j>=2:
                c=high(R-1)/Q(2*R-2,j-2,R-1)
                assert all(high(t)==c*Q(2*R-2,j-2,t) for t in range(R))
                current[l+1]+=edge[l]*c*c
            else:
                assert all(high(t)==0 for t in range(R))
        digest.update(str(edge).encode('ascii'))
    assert current==[1]
    return dict(N=N,nonnegative_radii_checked=testcount,edges=N*(N+1)//2,
                edge_hash=digest.hexdigest())
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled.')
    limit=int(sys.argv[1]) if len(sys.argv)>1 else 30
    reports=[]
    for N in range(2,limit+1):
        reports.append(check(N))
        if N%5==0:print('N',N,'verified',flush=True)
    out=dict(passed=True,minimum=2,maximum=limit,records=reports)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
