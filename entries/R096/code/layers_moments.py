"""Check the conditional kernel by comparing its direct subset counts to beta moments."""
from math import comb,prod,factorial
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import sys,json,hashlib

def C(n,i):return comb(n,i) if 0<=i<=n else 0
@lru_cache(None)
def moment(b):
    # 1/4 B(b,3/2)
    if b==1:return F(1,6)
    return moment(b-1)*F(2*b-2,2*b+1)
def check(N,k):
    n=2*N
    p=k-1
    q=n-k
    r=N-k
    L=2*r+1
    scale=F(factorial(p)*factorial(q),factorial(n))
    partial=sum(C(n,a) for a in range(k%2,k,2))
    beta=F(2**(n-1)-2*partial,C(n,k))
    assert beta>=1
    # Direct pair counts in the n-dimensional cube.
    masses=[F(0)]*k
    for a in range(k%2,k,2):
        for b in range(k%2,k+1,2):
            factor=beta if b==k else F(1)
            for i in range(min(a,b)+1):
                h=(a+b)//2-i
                masses[h]+=factor*(C(n,a)*C(a,i)*C(n-a,b-i))
    levels=[scale*masses[h]/(C(p,h)*C(q,h)) for h in range(p,-1,-1)]
    assert levels[0]==beta*p/(k*(L+1))
    # The one-step recurrence for raw Krawtchouk coefficients.
    for x in range(p+1):
        a=(k-x)*(2*x+L+1)*(2*x+L)
        b=2*(2*p-2*x+1)*x*(L+x)
        assert a*levels[x]-b*levels[x-1]==beta*(p-x)*(L+x)+(1-beta)*x*(k-x)
    c=[F(1)]
    for i in range(r):
        c.append(c[-1]*F((r-i)*(L-2*i),2*(i+1)*(k+i)))
    S=[F(0)]+[sum(d*moment(i+a) for i,d in enumerate(c)) for a in range(1,p+1)]
    assert (L+2)*(L+3)*S[1]==(k+L)*n*beta/(k*(L+1))-p
    arr=levels[:]
    for a in range(1,p+1):
        arr=[b-a0 for a0,b in zip(arr,arr[1:])]
        assert -arr[0]*C(p,a)==S[a]>0
        if a>=2:
            u=(2*a+L+1)*(2*a+L)
            v=2*k+L-L**2+(a-1)*(4*k+2-4*L-8*a)
            w=-4*(a-2)*(k+1-a)
            assert u*S[a]+v*S[a-1]+w*S[a-2]==(p if a==2 else 0)
    # Direct eigenvalues on the nonconstant components of the p-subset slice.
    for ell in range(1,p+1):
        val=sum((-1)**i*C(ell,i)*sum(C(p-ell,u)*C(q-ell,u)*levels[p-u-i]
                    for u in range(p-ell+1)) for i in range(ell+1))
        assert val<0
    return S[1:]
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    limit=int(sys.argv[1]) if len(sys.argv)>1 else 32
    digest=hashlib.sha256()
    ncase=nentry=0
    for N in range(2,limit+1):
        for k in range(2,N+1):
            a=check(N,k)
            ncase+=1
            nentry+=len(a)
            digest.update(repr(a).encode('ascii'))
        if N%5==0:print('N',N,flush=True)
    result=dict(passed=True,max_N=limit,stages=ncase,positive_moments=nentry,
                negative_nonconstant_eigenvalues=nentry,sha256=digest.hexdigest())
    print(result)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
