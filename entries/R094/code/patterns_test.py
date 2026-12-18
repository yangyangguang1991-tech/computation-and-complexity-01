"""Necessary polynomial for optimal total functions with m+1 minority weights.
Integer root search by Descartes subdivision. No floating point estimates.
"""
from math import prod,gcd,lcm,comb,factorial
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from functools import lru_cache
import json,sys
def unit(v):
    l=lcm(*(t.denominator for t in v))
    a=[int(x*l) for x in v]
    g=gcd(*a)
    assert g
    return tuple(y//g for y in a)
def mul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                r[i+j]+=x*y
    return r
def val(a,x):
    b=0
    for c in reversed(a):b=x*b+c
    return b
def trimmed(p):
    while p and not p[-1]:p.pop()
    assert p
    return p
def shift(p,x):
    # Horner expansion at x
    a=[p[-1]]
    for c in p[-2::-1]:
        a=mul(a,[x,1])
        a[0]+=c
    return a
def roots(p):
    """All nonnegative integer roots, including zero."""
    p=trimmed(list(p))
    results=[]
    def visit(q,L,r):
        # q(X)=p(L+X), search open interval (L,L+r)
        if r<=1:return
        # Sign coefficients of (1+t)^d q(r*t/(1+t)), reversed order:
        # sum_i q_i r^i (1+t)^(d-i)
        c=shift([v*r**i for i,v in enumerate(q)][::-1],1)
        if min(c)>=0 or max(c)<=0:return
        j=r//2
        a=shift(q,j)
        if not a[0]:results.append(L+j)
        visit(q,L,j)
        visit(a,L+j,r-j)
    if not p[0]:results.append(0)
    if min(p)<0<max(p):
        u=1
        while True:
            z=shift(p,u)
            if min(z)>=0 or max(z)<=0:break
            u*=2
        if not z[0]:results.append(u)
        visit(p,0,u)
    assert all(not val(p,i) for i in results)
    return sorted(results)
@lru_cache(None)
def basis(m):
    # N=m+1+X. Obtain D F and D F' as polynomials using the integer nodes
    # X=0,...,2m and Newton interpolation on consecutive points.
    rows=[]
    for N in range(m+1,m+2*m+2):
        D=prod((N+i)**2 for i in range(1,m+1))
        v=[F(D)]
        for a in range(1,m+1):
            g=prod((F(j*j,j*j-a*a) for j in range(m+1,N+1)),start=F(D))
            der=g*sum(F(2*a,j*j-a*a) for j in range(m+1,N+1))
            v.extend([g,der])
        rows.append(v)
    columns=[]
    for y in zip(*rows):
        q=list(y)
        a=[F(0)]*len(q)
        b=[1]
        for i in range(len(y)):
            for j,w in enumerate(b):a[j]+=q[0]*w/factorial(i)
            q=[r-l for l,r in zip(q,q[1:])]
            b=mul(b,[-i,1])
        columns.append(a)
    k=lcm(*(x.denominator for a in columns for x in a))
    return [[int(x*k) for x in a] for a in columns]
def relation(m,A):
    C=tuple(x for x in range(-m,m+1) if x not in A)
    lag=[]
    for a in A:
        d=prod(a-b for b in A if a!=b)
        s=sum(F(2,a-b) for b in A if a!=b)
        lag.append((a,d,s))
    def data(t):
        # t=None returns the leading Hermite coefficient
        v=[F(0)]*(2*m+1)
        for a,d,s in lag:
            k=max(0,2*abs(a)-1)
            if t is None:
                g=F(1,d*d)
                v[k]-=s*g
            else:
                p=F(prod(t-b for b in A if b!=a),d)**2
                g=(t-a)*p
                v[k]+=p-s*g
            if a:v[k+1]+=g if a>0 else -g
        return v
    if A!=tuple(-a for a in A[::-1]):
        return 'asymmetric',unit(data(None))
    i=next(k for k in range(m+1) if ((m-k in A)!=(k%2==0)))
    accepting=i%2==1
    S=C if accepting else A
    def target(x):
        if not accepting:return data(x)
        p=[F(0)]*(2*m+1)
        p[max(0,2*x-1)]=F(1)
        return p
    def column(x,j):
        return (prod(h*h-x*x for h in range(m-j+1,m+1))*
                prod((x-c)**2 for c in S if abs(c)<=m-j))
    coeff={}
    for h in list(range((i+1)%2,i,2))+[i]:
        x=m-h
        u=target(x)
        for j,a in coeff.items():
            f=column(x,j)
            u=[b-f*c for b,c in zip(u,a)]
        if h==i:return ('odd' if accepting else 'even'),unit(u)
        c=column(x,h)
        assert c>0
        coeff[h]=[b/c for b in u]
def run(m):
    count=dict(odd=0,even=0,asymmetric=0)
    nums=[]
    test=tuple(range(-m,m+1,2))
    for inside in combinations(range(1-m,m),m-1):
        if prod(m-x for x in inside)!=prod(m+x for x in inside):continue
        A=(-m,)+inside+(m,)
        if A==test:continue
        key,p=relation(m,A)
        count[key]+=1
        poly=unit([sum(x*y for x,y in zip(p,col)) for col in zip(*basis(m))])
        for u in roots(poly):
            n=m+1+u
            nums.append(dict(N=n,A=A,case=key,polynomial=poly))
    return dict(m=m,patterns=comb(2*m-1,m-1),after_endpoint_excluding_alternating=count,
                candidates=nums)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    cases=[]
    for m in range(1,int(sys.argv[1]) + 1):
        a=run(m)
        print(m,a['patterns'],a['after_endpoint_excluding_alternating'],len(a['candidates']),
              [(q['N'],q['A']) for q in a['candidates'][:5]],flush=True)
        cases.append(a)
    Path(__file__).with_suffix('.json').write_text(json.dumps(dict(passed=True,records=cases),indent=2)+'\n',encoding='utf8')
