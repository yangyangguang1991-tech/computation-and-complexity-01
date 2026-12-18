"""correction. Cross-check arbitrary d using root products, lower profiles,
dual Krawtchouk moments, triangular interpolation and direct subset counts.
Python standard library only. Requires parity_weak.py and moment_kernel.py."""
from pathlib import Path
import sys, json, hashlib
from functools import lru_cache
from fractions import Fraction as F
from math import prod,factorial
sys.path.insert(0,str(Path(__file__).resolve().parent))
from parity_weak import K,C,value,masses
from moment_kernel import theta2,diff,subset,beta
@lru_cache(None)
def true_row(N,d,k):
    # Direct backward polynomial synthesis with Fourier inversion by layer.
    ps=masses(N,d,k)
    assert ps[k]>0 and min(ps.values())>=0
    return {j:v*C(2*N,k)/(C(2*N,j)*ps[k]) for j,v in ps.items()}
@lru_cache(None)
def extension(N,d,k):
    n=2*N
    r=N-k
    L=d-2
    xs=range(N-k%2,-N-1,-2)
    if d==2:return {x:1/theta2(N,k) for x in xs}
    if k==N:
        u=extension(N-1,d-1,k-1)
        w={0:2-u[0]}
        for x in range(2,N+1,2):
            # The prefactor is zero if x=N.
            w[x]=2*(1+sum(u[y] for y in range(2,x,2)))+F(N-x,N)*u.get(x,0)
            w[-x]=(-1)**L*w[x]
        return w
    a=extension(N,d,k+1)
    b=extension(N-1,d-1,k)
    norm=n-k+k*a.get(r+1,0)+F((n-k)*(n-k-1)-k*(k-1)*b.get(r+1,0),k+1)
    assert norm>0
    return {x:((N+x)*a.get(x-1,0)+(N-x)*a.get(x+1,0)+
        F(1,k+1)*((N+x)*(N+x-1)*b.get(x-1,0)-(N-x)*(N-x-1)*b.get(x+1,0)))/norm for x in xs}
@lru_cache(None)
def Q(N,i,x):return F(factorial(i)*K(N,i,x),2**i)
def validate_profile(N,d,k):
    n=2*N
    r=N-k
    L=d-2
    f=true_row(N,d,k)
    w=extension(N,d,k)
    assert all(w[N-j]==y for j,y in f.items() if j<k)
    v=diff([w[x] for x in sorted(w)])
    assert v[L]>0 and not any(v[L+1:])
    assert all(w[-x]==(-1)**L*y for x,y in w.items())
    c=[]
    for i in range(L+1):
        assert sum(C(n,N-x)*y*x**i for x,y in w.items() if abs(x)<=r)==C(n,k)*(r**i+(-1)**L*(-r)**i)
        ct=sum(C(n,N-x)*y*Q(N,i,x) for x,y in w.items())
        ct/=F(2**(n-1)*factorial(i)**2*C(n,i),4**i)
        c.append(ct)
        if (i-L)%2==0:
            assert sum(y*K(N,j,N-i) for j,y in f.items())==ct*F(factorial(i)*2**(n-2),2**i)
        else:assert not ct
    assert all(sum(ci*Q(N,i,x) for i,ci in enumerate(c))==y for x,y in w.items())
    return c
@lru_cache(None)
def lift(N,k,a,i):
    if not i:return beta(N,k,a)
    p=k-1
    return p*((2*N-a)*lift(N-1,p,a-1,i-1)-(p-a)*lift(N-1,p,a,i-1))
def validate_high(N,d,k,c):
    n=2*N
    p=k-1
    f=true_row(N,d,k)
    co=[ci*ci/C(n-i,i) for i,ci in enumerate(c)]
    v=diff(subset(N,k,f))
    vals=[]
    for a in range(d-1,k):
        lhs=-C(p,a)*v[a]
        rhs=sum(x*lift(N,k,a,i) for i,x in enumerate(co))
        assert lhs==rhs>0,(N,d,k,a,lhs,rhs)
        vals.append(lhs)
    # The residual in (3) must vanish at all remaining nodes after a triangular fit.
    residual=[(v*F(2**k,factorial(k)))**2 for v in value(N,d,k)]
    for i in range(d):
        M=N-i
        j=k-i
        if i<len(co):
            u=theta2(M,j)
            for t in range(M+1):
                T=sum(K(M,h,t) for h in range(j%2,j,2))+u*K(M,j,t)
                residual[t]-=co[i]*T*T
        diag=residual[M]/C(2*M,j)**2
        residual=[(residual[t]-diag*K(M,j,t)**2)/(4*(M*M-t*t)) for t in range(M)]
    assert not any(residual),(N,d,k,residual)
    return vals
def run(limit):
    rows=[]
    sha=hashlib.sha256()
    for N in range(2,limit+1):
        profiles=moments=arrays=signs=0
        for d in range(2,N+1):
            for k in range(0,N+1):
                c=validate_profile(N,d,k)
                profiles+=1
                moments+=len(c)
                sha.update(repr((N,d,k,c)).encode('ascii'))
                if k>=d:
                    vals=validate_high(N,d,k,c)
                    arrays+=1
                    signs+=len(vals)
                    sha.update(repr(vals).encode('ascii'))
        rows.append(dict(N=N,profiles=profiles,moments=moments,arrays=arrays,negative_differences=signs))
        if N%4==0:print(rows[-1],flush=True)
    out=dict(passed=True,limit=limit,sha256=sha.hexdigest(),rows=rows,
        totals={a:sum(x[a] for x in rows) for a in rows[0] if a!='N'})
    print(out['totals'],flush=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    run(int(sys.argv[1]) if len(sys.argv)>1 else 20)
