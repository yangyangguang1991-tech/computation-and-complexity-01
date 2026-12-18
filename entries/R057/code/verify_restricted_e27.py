"""Exact certificate for an E27 bound on every qubit bipartition.
Runs with Python 3.10+, standard library only. Keep assertions on.
"""
from functools import lru_cache
from itertools import combinations, product
from collections import Counter
from math import prod
from itertools import combinations_with_replacement as cwr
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

@lru_cache(maxsize=100000)
def N(x,k=512):
    """Number of affine cubes inside eight initial intervals, in size k."""
    y = tuple(i for i,t in enumerate(x) if t<k)
    if len(y)<=4:
        if y in planes:
            return k*M(tuple(sorted(x[i] for i in y)))
        return k**(4-len(y))*prod(x[i] for i in y)
    h = k//2
    return sum(N(tuple(a-h if b else min(a,h) for a,b in zip(x,v)),h)
               for v in P if all(not b or a>h for a,b in zip(x,v)))

# Comparison to establish: 500 N >= 251 Q.
K=(292,300,324,348,372,392,412,432,448)
L=100000
U=(1654984,1672210,1737811,1801025,1862094,1911495)
W=(1673178,1692375,1758767,1822743,1884549,1934545,1983282,2030849,2072112)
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
    # Test all three terms in the maximum J, after clearing denominators.
    n=16
    tests=0
    for row,p,q in ((U,8,4),(W,12,6)):
        for i in range(len(row)-1):
            for j in range(n):
                def endpoints(xs):
                    return tuple((n-u)*xs[i]+u*xs[i+1] for u in (j,j+1))
                H=(n,n)
                x=endpoints(K)
                z=tuple(512*n-t for t in x)
                left=[4*y for y in power(endpoints(row),p)]
                for t,s in [(z,x),(tuple(t-256*n for t in x),(256*n,256*n))]:
                    b=[3*a-b+2*c for a,b,c in zip(power(s,4),
                        mul(power(s,2),power(t,2)),power(t,4))]
                    if s==x:
                        b=mul(power(x,q-4),power(H,p-q),b)
                        scale=1
                    else:
                        b=mul(power(x,q),power(H,p-q-4),b)
                        scale=256**4
                    assert len(left)==len(b)==p+1
                    assert all(scale*a>=L**p*y for a,y in zip(left,b))
                    tests+=len(left)
                b=mul(power(x,q),power(H,p-q))
                assert all(a>=3*L**p*y for a,y in zip(left,b))
                tests+=len(left)
    return tests

def central():
    # Sort a greedily chosen affine basis. Four additional slots
    # are still unconstrained except for e>=c and f,g,h>=d.
    tests=0
    for a,b,c,d in cwr(range(6),4):
        for e in range(c,6):
            for f,g,h in product(range(d,6),repeat=3):
                ix=(a,b,c,e,d,f,g,h)
                v=N(tuple(K[i] for i in ix))
                assert 500*v*L**8>=251*prod(U[i] for i in ix)
                tests+=1
    return tests

outer, outcomes = Counter(), Counter()
def check(c,d,h):
    outer[h]+=1
    assert h//4<=c<=d<2*h and h<=d and h & (h-1)==0
    C,D=c+1,d+1
    baseline=N((c,c,c,c,d,d,d,d),2*h)
    if 500*baseline>=251*C**3*D:
        outcomes['simple']+=1
        return
    if h>=64:
        A,R=73*h//64,7*h//4
        # Two low ranks or two high nonbasis ranks.
        ok=(500*N((min(A,c),min(A,c),c,c,d,d,d,d),2*h)>=251*min(A,C)**2*C*D)
        if ok and C>A:
            ok=(500*N((c,c,c,max(R,c),d,d,d,max(R,d)),2*h)>=251*C**3*D
                and 500*N((c,c,c,c,d,d,max(R,d),max(R,d)),2*h)>=251*C**3*D)
        if ok:
            outcomes['refined']+=1
            return
    assert h<2**14,(c,d,h)
    outcomes['split']+=1
    for i,j in product(range(2),repeat=2):
        if 2*c+i<=2*d+j:
            check(2*c+i,2*d+j,2*h)

from itertools import permutations
layouts=[]
for e in range(2,7):
    q=[i for i in range(2,7) if i!=e]
    for t in permutations(q[1:]):
        layouts.append((0,1,e,q[0],*t))
assert len(set(layouts))==30

S=240*L  # 240 is a multiple of every knot spacing.
weight={}
for i,(x,y) in enumerate(zip(K,K[1:])):
    assert 240%(y-x)==0
    for r in range(x,y+1):
        weight[r]=((y-r)*W[i]+(r-x)*W[i+1])*(240//(y-x))
history,bounds=Counter(),Counter()
masks=list(product(range(2),repeat=6))

def middle(lo,hi,mode,p,depth=0):
    history[depth]+=1
    a=hi[0] if mode else K[0]
    z=max(K[5],lo[5]) if mode else lo[5]
    t=p[3]  # greedy fourth basis rank, either 2 or 3
    def count(row):
        r=row+(z,)
        return N((a,*(r[j] for j in p)))
    # Direct rank comparison: push the other basis ranks up,
    # nonbasis ranks down, using N/r_i monotonicity.
    q=tuple(hi[j] if j in (0,1,t) else lo[j] for j in range(6))
    if 500*count(q)>=251*a*hi[0]*hi[1]*hi[t]:
        bounds['direct']+=1
        return
    # The reduced six-variable inequality is separately concave
    # after subtracting the multilinear product of majorants.
    for mask in masks:
        r=tuple(hi[j] if bit else lo[j] for j,bit in enumerate(mask))
        if 500*count(r)*S**6 < 251*a*prod(weight[x] for x in r):
            break
    else:
        bounds['interpolated']+=1
        return
    bounds['split']+=1
    j=max(range(6),key=lambda k:(hi[k]-lo[k])*(2 if k in (0,5) else 1))
    m=(lo[j]+hi[j])//2
    assert lo[j]<m<hi[j] and depth<24,(lo,hi,mode,p)
    middle(lo,tuple(min(v,m) if k<=j else v for k,v in enumerate(hi)),mode,p,depth+1)
    middle(tuple(max(v,m) if k>=j else v for k,v in enumerate(lo)),hi,mode,p,depth+1)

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
    assert N((43,)*8,64)==1487389 and 251*43**4>500*1487389
    lines=verify_lines()
    knots=central()
    for c in range(1,8):
        for d in range(max(c,4),8):
            check(c,d,4)
    for box in cwr(range(len(K)-1),6):
        lo=tuple(K[j] for j in box)
        hi=tuple(K[j+1] for j in box)
        for mode in (0,1):
            for p in layouts:
                middle(lo,hi,mode,p)
    assert sum(outer.values())==sum(outcomes.values())
    assert sum(history.values())==sum(bounds.values())
    print(json.dumps(dict(status='ok',ratio='500/251',cube_cross_checks=S,
                          line_coefficients=lines,central_knots=knots,
                          outer=outer,outer_counts=outcomes,
                          middle=history,middle_counts=bounds),
                     sort_keys=True,indent=2))

if __name__=='__main__':
    main()
