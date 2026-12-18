"""Equality examples checked by direct images and elimination, including shortenings."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb
import json

def systematic(A):
    return [[int(i==h) for h in range(len(A))]+r for i,r in enumerate(A)]
P=[list(map(int,s)) for s in ('011111','101221','110122','121012','122101','112210')]
golay=systematic(P)
rm=[[1]*8]+[list(r) for r in zip(*product(range(2),repeat=3))]
def pg(q,j,t=1):
    cols=[v for v in product(range(q),repeat=j) if next((x for x in v if x),0)==1]
    return [list(r) for r in zip(*(cols*t))]
def shorten(G,d):
    assert all(row[h]==(i==h) for i,row in enumerate(G) for h in range(d))
    return [row[d:] for row in G[d:]]
def rank(G,S,q):
    A=[[r[i] for i in S] for r in G]
    p=0
    for c in range(len(S)):
        u=next((i for i in range(p,len(A)) if A[i][c]),None)
        if u is None: continue
        A[p],A[u]=A[u],A[p]
        for i in range(p+1,len(A)):
            a,b=A[p][c],A[i][c]
            A[i]=[(a*x-b*y)%q for x,y in zip(A[i],A[p])]
        p+=1
    return p
def words(G,q):
    return [bytes(sum(x*y for x,y in zip(z,c))%q for c in zip(*G))
            for z in product(range(q),repeat=len(G))]
def check(tag,q,G):
    j,n=len(G),len(G[0])
    H=n-j+2
    assert H>=q+1 and rank(G,range(n),q)==j
    hist=Counter()
    code=words(G,q)
    for S in combinations(range(n),j):
        r=rank(G,S,q)
        hist[r]+=1
        assert len({tuple(a[i] for i in S) for a in code})==q**r
    assert set(hist)<={j-1,j}
    size=sum(c*q**r for r,c in hist.items())
    F=Fraction(size,q**j*comb(n,j))
    assert F==1-Fraction((q-1)*(H-q-1),q*(q+1)*(H-1))
    return dict(family=tag,n=n,j=j,q=q,H=H,histogram=hist,supports=comb(n,j),size_sum=size,coverage=str(F))
assert __debug__
assert all(sum(x*y for x,y in zip(a,b))%3==0 for a in golay for b in golay)
assert Counter(sum(x!=0 for x in a) for a in words(golay,3))=={0:1,6:264,9:440,12:24}
assert Counter(sum(a) for a in words(rm,2))=={0:1,4:14,8:1}
cases=[check('line',q,pg(q,2,t)) for q in (2,3) for t in range(1,9)]
cases.extend(check('parity',2,systematic([[1]]*j)) for j in range(2,13))
cases.extend(check('RM',2,shorten(rm,4-j)) for j in (3,4))
cases.append(check('plane',3,pg(3,3)))
cases.extend(check('Golay',3,shorten(golay,6-j)) for j in range(3,7))
print(json.dumps(dict(cases=len(cases),supports=sum(c['supports'] for c in cases),
                       RM=rm,Golay=golay,results=cases),sort_keys=True,indent=2))
