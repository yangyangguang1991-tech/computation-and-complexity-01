"""Exact small tests for both inclusion-exclusions in R108. No external modules."""
from itertools import product,combinations,combinations_with_replacement
from math import comb,factorial,prod
from collections import Counter
from fractions import Fraction
from pathlib import Path
import json
def vectors(q,k):return list(product(range(q),repeat=k))
def normalized(v):return next((x for x in v if x),0)==1
def normalize(q,v):
    h=next((x for x in v if x),1)
    return tuple((x*pow(h,-1,q))%q for x in v)
def add(q,v,w,h=1):return tuple((a+h*b)%q for a,b in zip(v,w))
def table(q,k):
    G=vectors(q,k);rev={x:i for i,x in enumerate(G)}
    return G,[[[rev[add(q,x,y,h)] for y in G] for x in G] for h in range(q)]
def ev(form,ys,tab):
    v=0
    for h,y in zip(form,ys):v=tab[h][v][y]
    return v
def check(q,n,width,s,a,target):
    u=n*width; S=vectors(q,u);G,tab=table(q,a)
    def support(x):return {i for i in range(n) if any(x[width*i:width*(i+1)])}
    E=[e for e in S if normalized(e) and len(support(e))<=s]
    Y=tuple(y for y,v in enumerate(G) if target(v))
    T=set(Y); M=len(E); N=len(G)
    # Direct all maps versus greedy independent-set sieve.
    direct=0
    for ys in product(range(N),repeat=u):
        if all(ev(e,ys,tab) not in T for e in E):direct+=1
    cache={}
    count={():1}
    polys=[1]+[0]*u
    for k in range(1,u+1):
        for J in combinations(range(M),k):
            span={}
            dep=False
            for c in vectors(q,k):
                w=tuple(sum(c[b]*E[i][j] for b,i in enumerate(J))%q for j in range(u))
                if w in span:dep=True;break
                span[w]=c
            if dep:continue
            bad=tuple(sorted(c for i,w in enumerate(E) if i not in J and (c:=span.get(w)) is not None
                       and all(h==0 or j<i for j,h in zip(J,c))))
            if (k,bad) not in cache:
                cache[k,bad]=sum(1 for ys in product(Y,repeat=k) if all(ev(c,ys,tab) not in T for c in bad))
            count[J]=cache[k,bad]
            polys[k]+=(-1)**k*count[J]
    assert direct==sum(t*N**(u-i) for i,t in enumerate(polys))
    # Exact d! N^d times the coefficient after removing the exponential.
    dh=[]; tested=0; clear=0
    for d in range(1,5):
        value=0
        for ids in combinations_with_replacement(range(M),d):
            marks=[support(E[i]) for i in ids]
            toggle=any(len(t)==s and all(not t&v for j,v in enumerate(marks) if i!=j) for i,t in enumerate(marks))
            mult=factorial(d)//prod(factorial(x) for x in Counter(ids).values())
            z=sum((-1)**k*len(Y)**(d-k)*count.get(J,0) for k in range(d+1) for J in combinations(ids,k))
            if toggle:
                assert not z
                clear+=mult
            tested+=mult
            value+=mult*z
        assert value==sum(comb(d,k)*factorial(k)*polys[k]*(M*len(Y))**(d-k) for k in range(min(d,u)+1))
        dh.append(value)
    return dict(q=q,n=n,width=width,s=s,a=a,reps=M,masks=list(Y),maps=N**u,avoid=direct,
                coeff=polys,corrected_scaled=dh,tuples=tested,isolated=clear)
def nearby(q):
    # The overlapping quotient pair (x,y,z) -> (x,y),(x,z), omit lines with x=0.
    G=vectors(q,3)
    L=[(i,h) for i in [1,2] for h in range(q)]
    masks={l:{v for v in G if v[0] and v[l[0]]==v[0]*l[1]%q} for l in L}
    E=list(product(L[:q],L[q:]))
    z=Fraction(-1,11)
    direct=0
    for k in range(2*q+1):
        for SS in combinations(L,k):
            union=set().union(*(masks[l] for l in SS))
            edges=sum(a in SS and b in SS for a,b in E)
            assert len(union)==(q-1)*(q*k-edges)
            direct+=z**k*2**edges
    via=0
    for i in range(len(E)+1):
        for F in combinations(E,i):
            b=len({x for pair in F for x in pair})
            via+=z**b*(1+z)**(2*q-b)
    assert direct==via
    return [q,2**len(L),2**len(E),str(via)]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    tests=[
        check(2,4,1,2,3,lambda v: v[:2]==(0,0) or v[::2]==(1,1)),
        check(3,3,1,2,2,lambda v: not v[0]),
        check(2,2,2,2,4,lambda v: not any(v[:3])),
        check(2,4,1,3,4,lambda v: v in [(0,)*4,(1,)*4]),
        check(3,3,1,2,3,lambda v: v[0]==v[1]==0),
        check(2,2,2,2,4,lambda v: not any(v)),
        check(2,4,1,2,4,lambda v: v[0]==v[1]==v[2]==0)
    ]
    rec=dict(checks=tests,near=[nearby(q) for q in (2,3)],passed=True)
    print(rec,flush=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(rec,indent=1)+'\n',encoding='utf8')
