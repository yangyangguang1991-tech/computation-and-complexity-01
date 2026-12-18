"""product auxiliary independent Wick audit, Python stdlib only.
Exhaust all perfect matchings up to 12 endpoints and all crossing pair choices.
Also compute one-site sign expectation directly over F2^2 for <=4 chords.
No finite checks substitute for the asymptotic proof.
"""
from itertools import product
from math import comb
from fractions import Fraction as F
import json
if not __debug__: raise RuntimeError('Use without -O')

def pairings(I):
    if not I:
        yield ()
        return
    for j in range(1,len(I)):
        for tail in pairings(I[1:j]+I[j+1:]):
            yield ((I[0],I[j]),)+tail

def interlaced(p,q):
    a,b=p
    x,y=q
    return int((a<x<b) != (a<y<b))

def matrix(p):
    return [[interlaced(a,b) for b in p] for a in p]

def rank(M):
    basis={}
    for row in M:
        n=sum(t<<i for i,t in enumerate(row))
        while n:
            j=n.bit_length()
            if j not in basis:
                basis[j]=n
                break
            n^=basis[j]
    return len(basis)

def audit(k):
    counts={}
    moves=0
    signs=0
    max_by_rank={}
    for p in pairings(tuple(range(2*k))):
        M=matrix(p)
        r=rank(M)
        assert r%2==0
        counts[r]=counts.get(r,0)+1
        for i,(a,c) in enumerate(p):
            for j,(b,d) in enumerate(p):
                if not a<b<c<d:continue
                moves+=1
                rest=[h for h in range(k) if h!=i and h!=j]
                A=list(range(a+1,b));B=list(range(b+1,c));C=list(range(c+1,d))
                D=list(range(d+1,2*k))+list(range(0,a))
                y=C+B+A+D
                q=[tuple(sorted((y.index(p[h][0]),y.index(p[h][1])))) for h in rest]
                N=matrix(q)
                assert N==[[M[h][l]^(M[h][i]*M[j][l])^(M[h][j]*M[i][l]) for l in rest] for h in rest]
                assert rank(N)+2==r
                # recover from output matching and a, |A|, |B|, |C|
                b2=a+len(A)+1;c2=b2+len(B)+1;d2=c2+len(C)+1
                edges=q+[(2*k-4,2*k-3),(2*k-2,2*k-1)]
                reinsertion=(list(range(c2+1,d2))+list(range(b2+1,c2))+list(range(a+1,b2))
                          +list(range(d2+1,2*k))+list(range(a))+[a,c2,b2,d2])
                assert sorted(tuple(sorted((reinsertion[u],reinsertion[v]))) for u,v in edges)==list(p)
        if k<=4:
            for t in range(1,4):
                z=0
                for s in product(range(4),repeat=k):
                    # distinct nonidentity single Pauli letters anticommute
                    parity=sum(M[i][j] and s[i]!=0 and s[j]!=0 and s[i]!=s[j]
                               for i in range(k) for j in range(i))
                    z+=(-1)**parity*t**sum(u!=0 for u in s)
                z=F(z,(1+3*t)**k)
                assert abs(z)<=F(4,5)**r
                if r==0:assert z==1
                max_by_rank[r]=max(max_by_rank.get(r,0),abs(z))
                signs+=1
    assert counts[0]==comb(2*k,k)//(k+1)
    for r,N in counts.items():
        assert N<=counts[0]*(2*k)**(2*r)
    return dict(k=k,ranks=counts,all_pivots=moves,direct_sign_polynomials_evaluated=signs,
                max_abs_sign={r:str(y) for r,y in max_by_rank.items()})
if __name__=='__main__':
    print(json.dumps(dict(checks=[audit(k) for k in range(1,7)],status='ok'),indent=2))
