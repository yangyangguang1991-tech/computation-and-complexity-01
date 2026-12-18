"""Exact certificate for an E27 bound on every qubit bipartition.
Runs with Python 3.10+, standard library only. Keep assertions on.
"""
from functools import lru_cache
from itertools import combinations, product
from collections import Counter
from math import prod,comb
import json

assert __debug__
P = tuple(tuple((a & i).bit_count() % 2 ^ b for i in range(8))
          for a in range(8) for b in range(2))
assert len(set(P)) == 16 and Counter(map(sum, P)) == {0:1, 4:14, 8:1}
planes = {tuple(i for i in range(8) if v[i]) for v in P if sum(v)==4}
assert planes == {s for s in combinations(range(8), 4)
                  if s[0] ^ s[1] ^ s[2] ^ s[3] == 0}
even = tuple(v for v in product(range(2), repeat=4) if sum(v)%2 == 0)

@lru_cache(maxsize=32768)
def M(x):
    """Count an XOR-zero four-tuple in the four initial intervals."""
    k = 1 << (x[-1]-1).bit_length()
    if x[-1]==k:
        return prod(x[:3])
    h = k//2
    return sum(M(tuple(sorted(a-h if b else min(a,h) for a,b in zip(x,v))))
               for v in even if all(not b or a>h for a,b in zip(x,v)))

@lru_cache(maxsize=32768)
def N(x,k):
    """Number of affine cubes inside eight initial intervals, in size k."""
    y = tuple(i for i,t in enumerate(x) if t<k)
    if len(y)<=4:
        if y in planes:
            return k*M(tuple(sorted(x[i] for i in y)))
        return k**(4-len(y))*prod(x[i] for i in y)
    h = k//2
    return sum(N(tuple(a-h if b else min(a,h) for a,b in zip(x,v)),h)
               for v in P if all(not b or a>h for a,b in zip(x,v)))

# Four knots and three piecewise linear majorants. Values scaled by 10^5.
K=(272,300,339,384)
L=100000
U=(1619690,1672544,1777938,1892267)
V=(2600607,2722764,2923967,3144482)
Z=(1650892,1733783,1843037,1961552)

def mul(*factors):
    p=[1]
    for q in factors:
        r=[0]*(len(p)+len(q)-1)
        for i,u in enumerate(p):
            for j,v in enumerate(q):
                r[i+j]+=u*v
        p=r
    return p

def power(p,n):
    return mul(*([p]*n))

def verify_lines():
    # Prove an inequality on each of 16 equal parts of each knot interval.
    # The variable x and line ordinate y have a common projective denominator.
    n=16
    tests=0
    for i in range(3):
        for j in range(n):
            def endpoints(row):
                return tuple((n-u)*row[i]+u*row[i+1] for u in (j,j+1))
            H=(n,n)
            x=endpoints(K)
            z=tuple(512*n-t for t in x)
            t=[3*a-b+2*c for a,b,c in zip(power(x,4),
                 mul(power(x,2),power(z,2)),power(z,4))]
            for row,p,q in ((U,8,4),(V,12,7)):
                left=[4*y for y in power(endpoints(row),p)]
                for b in (t,[3*a for a in power(x,4)]):
                    right=mul(power(H,p-q),power(x,q-4),b)
                    assert len(left)==len(right)==p+1
                    assert all(a>=L**p*y for a,y in zip(left,right))
                    tests+=len(left)
            assert all(a>=L**2*b for a,b in zip(
                power(endpoints(Z),2),mul(x,H)))
            tests+=3
    return tests

def middle():
    # No use of affine symmetry is required. Check every knot assignment.
    tests=[0,0]
    for s in product(range(4),repeat=8):
        v=N(tuple(K[i] for i in s),512)
        assert 25*v*L**8>=12*prod(U[i] for i in s)
        tests[0]+=1
    # The dropped (largest) slot is put at 7, its mate at 0 for counting.
    for s in product(range(4),repeat=7):
        v=N(tuple(K[i] for i in s)+(384,),512)
        assert 25*v*L**7>=12*Z[s[0]]*prod(V[i] for i in s[1:])
        tests[1]+=1
    return tests

cells, exits = Counter(),Counter()
def check(c,d,h):
    cells[h]+=1
    assert h//4<=c<=d<2*h and h<=d and h & (h-1)==0
    C,D=c+1,d+1
    baseline=N((c,c,c,c,d,d,d,d),2*h)
    if 25*baseline>=12*C**3*D:
        exits['simple']+=1
        return
    if h>=16:
        A,R=17*h//16,3*h//2
        # Low first rank or two high nonbasis ranks.
        ok=(25*N((min(A,c),c,c,c,d,d,d,d),2*h)>=12*min(A,C)*C**2*D)
        if ok and C>A:
            ok=(25*N((c,c,c,max(R,c),d,d,d,max(R,d)),2*h)>=12*C**3*D
                and 25*N((c,c,c,c,d,d,max(R,d),max(R,d)),2*h)>=12*C**3*D)
        if ok:
            exits['refined']+=1
            return
    assert h<2**14,(c,d,h)
    exits['split']+=1
    for i,j in product(range(2),repeat=2):
        if 2*c+i<=2*d+j:
            check(2*c+i,2*d+j,2*h)

def main():
    # Cross-check N against the original affine-cube definition
    # in ambient dimension two, for all 4^8 rank assignments.
    S = 4**8
    hist = [0]*S
    for x,u,v,w in product(range(4),repeat=4):
        row=(x,x^u,x^v,x^u^v,w,w^u,w^v,w^u^v)
        hist[sum(a*4**i for i,a in enumerate(row))]+=1
    for i in range(8):
        for j in range(S):
            if (j>>(2*i))&3:
                hist[j]+=hist[j-4**i]
    for j,v in enumerate(hist):
        x=tuple(1+((j>>(2*i))&3) for i in range(8))
        assert N(x,4)==v
    assert N((43,)*8,64)==1487389 and 12*43**4>25*1487389
    lines=verify_lines()
    knot_counts=middle()
    for c in range(1,8):
        for d in range(max(c,4),8):
            check(c,d,4)
    assert sum(cells.values())==sum(exits.values())
    print(json.dumps(dict(status='ok',ratio='25/12',cube_cross_checks=S,
                          line_coefficients=lines,knot_counts=knot_counts,
                          cells=cells,total=sum(cells.values()),cases=exits),
                     sort_keys=True,indent=2))

if __name__=='__main__':
    main()