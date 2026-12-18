"""Independent arithmetic checks for the kernel reduction, endpoint comparisons
and finite coefficient tables. Uses integer subset counts and rational arithmetic.
No project imports and no dependence on the backward synthesis checker.
"""
from math import comb,prod,factorial
from fractions import Fraction as F
from pathlib import Path
import json,sys
def C(n,k):return comb(n,k) if 0<=k<=n else 0
def theta2(N,k):
    return F(2**(2*N-2)-sum(C(2*N,a) for a in range(k%2,k,2)),C(2*N,k))
def diff(v):
    out=[]
    while v:
        out.append(v[0])
        v=[b-a for a,b in zip(v,v[1:])]
    return out
def table(fn,deg):
    rows=[diff([fn(x,y) for x in range(deg+1)]) for y in range(deg+1)]
    co=list(map(list,zip(*(diff(col) for col in zip(*rows)))))
    assert min(map(min,co))>=0
    assert all(co[i][j]==0 for i in range(deg+1) for j in range(deg+1) if i+j>deg)
    return co
def G(k,r):
    q=k+2*r
    return 15*k*(k-1)+q*(2*r+1)*(5*k+(r-1)*(2*r-1))
def monotonicity(x,y):
    k=x+3
    r=y+1
    return G(k-1,r+1)*(r+2)**2-G(k,r)*(r+1)*(r+3)
def endpoint(x,y):
    k=x+4
    N=k+y
    n=2*N
    D=(N-2)**2+2*(k-1)*(N-2)+(k-1)*(2*k-3)
    return ((N*N+y*y)*(n-3)*(n-2)*(n-1)*D-
            2*(n-2)**2*(N-2)**2*(n-3)*N*N-8*(n-k-1)**2*N*N*D)
def beta(N,k,a):
    r=N-k
    # 1/4 integral t^(a-1) (1-t)^(1/2) C(t) dt
    B=F(1,6)
    for h in range(1,a): B*=F(2*h,2*h+3)
    coeff=1
    z=B
    for j in range(r):
        coeff*=F((r-j)*(2*r+1-2*j),2*(j+1)*(k+j))
        B*=F(2*(a+j),2*(a+j)+3)
        z+=coeff*B
    return z
def subset(N,k,P):
    # P maps each Fourier size to coefficient per subset. Remove top-top.
    n=2*N
    p=k-1
    q=n-k
    b=[F(0)]*k
    for u,cu in P.items():
        for v,cv in P.items():
            if u==v==k:continue
            for h in range(abs(u-v)//2,(u+v)//2+1):
                b[h]+=cu*cv*C(2*h,h+(u-v)//2)*C(n-2*h,(u+v)//2-h)
    seq=[b[h]*F(C(n,2*h),k*C(n,k)*C(p,h)*C(q,h)) for h in range(k)]
    return seq[::-1]
def one(N,k,theta):
    n=2*N
    H=n-1
    D=n-2
    r=N-k
    q=n-k
    p=k-1
    u=theta2(N-1,p)
    assert theta>0 and theta>=r
    assert 2*r*H*theta==k*(2*q*u-F(p*n*(r+1),D))
    if r in [1,2]:assert theta==r
    v=subset(N,k,{k:theta,**{i:N-i for i in range(k%2,k,2)}})
    if k>=3:
        w=subset(N-1,p,{p:u,**{i:1 for i in range(p%2,p,2)}})
        t=[H*v[x]-(x*(q-p+x)*w[x-1] if x else 0)+((p-x)**2*w[x] if x<p else 0)
              for x in range(k)]
        assert not any(diff(t)[2:])
        f=diff(v)
        s=[None]+[beta(N-1,p,a) for a in range(1,p+1)]
        for a in range(2,k):
            m=-C(p,a)*f[a]
            assert m==F(p,H)*((n-a)*s[a-1]-(p-a)*s[a])>0
            eig=sum((-1)**i*C(a,i)*sum(C(p-a,j)*C(q-a,j)*v[p-i-j] for j in range(p-a+1))
                    for i in range(a+1))
            assert eig<0
    if k==N:
        E=sum(C(p-1,j)*C(q-1,j)*(v[p-j]-v[p-j-1]) for j in range(p))
        assert (E>0 if N>=7 else E<0)
    if k>2:
        Z=D+2*H*theta/(k*u)
        nxt=r+1+(q+1)*(theta-r+q*theta*(u-1)/(k*u))/Z
        # Independently transform all coefficients of zF+(n^2-z^2)F_sub/k
        w={k:F(1),**{i:(N-i)/theta for i in range(k%2,k,2)}}
        y={p:F(1),**{i:1/u for i in range(p%2,p,2)}}
        a=[]
        for j in range(p%2,k+2,2):
            a.append((n-j)*w.get(j+1,0)+j*w.get(j-1,0)
                 +F(1,k)*((n-j)*(n-j-1)*y.get(j,0)-j*(j-1)*y.get(j-2,0)))
        assert a.pop()==0 and a[-1]>0
        assert all(a[j]/a[-1]==(N-i)/nxt for j,i in enumerate(range(p%2,p,2)))
        if N>=4:assert (r+2)/theta>=(r+3)/nxt
        return nxt
def run(limit):
    stages=modes=0
    for N in range(3,limit+1):
        theta=F(N,2*(N-1))
        for k in range(N,1,-1):
            theta=one(N,k,theta)
            stages+=1
            modes+=k-2
        if N%5==0:print(N,flush=True)
    out=dict(passed=True,Nmax=limit,stages=stages,modes=modes,
             first_table=table(monotonicity,6),second_table=table(endpoint,7))
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    print('passed',stages,modes)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled.')
    run(int(sys.argv[1]) if len(sys.argv)>1 else 32)
