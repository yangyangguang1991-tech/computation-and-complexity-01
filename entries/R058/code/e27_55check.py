"""Exact certificate for an E27 bound on every qubit bipartition.
Runs with Python 3.10+, standard library only. Keep assertions on.
"""
from functools import lru_cache
from itertools import combinations, product
from collections import Counter
from math import prod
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

# The desired inequality is 24 N >= 11 T. For the mixed-moment
# comparison use 4 T <= 3 sqrt(a*b*c*d*R*T0^3).
cells, exits = Counter(),Counter()

def check(c,d,h):
    cells[h]+=1
    assert h//2<=c<=d<2*h and h<=d and h & (h-1)==0
    C,D = c+1,d+1
    baseline = N((c,c,c,c,d,d,d,d),2*h)
    if 24*baseline>=11*C**3*D:
        exits['simple']+=1
        return
    if h>=256:
        A,B,R,T0 = (u*h//256 for u in (306,325,384,363))
        def enough(a,b,third,last1,last2,U,V):
            v = N((a,b,c,third,d,d,last1,last2),2*h)
            return 24*v >= 11*U*V*C*D
        # a <= A or b <= B. Other ranks take their inward extremum.
        ok = enough(min(c,A),c,c,d,d,min(C,A),C)
        if ok and C>A:
            ok = enough(min(c,B),min(c,B),c,d,d,min(C,B),min(C,B))
        if ok and C>B:
            # At least one nonbasis rank is >= R.
            ok = (enough(c,c,max(c,R),d,d,C,C) and
                  enough(c,c,c,d,max(d,R),C,C))
            # At least two nonbasis ranks are >= T0.
            if ok:
                ok = (enough(c,c,max(c,T0),d,max(d,T0),C,C) and
                      enough(c,c,c,max(d,T0),max(d,T0),C,C))
            if ok and d<T0:
                # All eight ranks lie in [A,R]. Divide first by abcd.
                ok = ((96*baseline)**2 * A*B*c*d >=
                      (33*C**3*D)**2 * R*T0**3)
        if ok:
            exits['refined']+=1
            return
    assert h < 2**15, (c,d,h)
    exits['split']+=1
    for i,j in product(range(2),repeat=2):
        if 2*c+i<=2*d+j:
            check(2*c+i,2*d+j,2*h)

def main():
    # Cross-check N against the original affine-cube definition
    # in ambient dimension two, for all 4^8 rank assignments.
    from itertools import accumulate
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
    assert (1<<3)*256**2 < 306**2*8
    assert 20*256 <= 17*306 and 20*384<=17*512
    for c in range(1,4):
        for d in range(max(c,2),4):
            check(c,d,2)
    assert sum(cells.values())==sum(exits.values())
    print(json.dumps(dict(status='ok',ratio='24/11',cube_cross_checks=S,
                          cells=cells,total=sum(cells.values()),cases=exits),
                     sort_keys=True,indent=2))

if __name__=='__main__':
    main()