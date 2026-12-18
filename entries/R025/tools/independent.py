"""Exhausts all admissible two-uniform families on four to six elements and compares the optimum for every exact pair budget."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def shadow(sets):
    return {s ^ (1 << j) for s in sets for j in range(s.bit_length()) if s >> j & 1}

for n in (4,5,6):
    edges=[(1<<a)|(1<<b) for a,b in combinations(range(n),2)]
    best=Counter()
    for mask in range(1<<len(edges)):
        S=[e for b,e in enumerate(edges) if mask>>b&1]
        counts=[sum((x&y)==0 for y in S) for x in S]
        if max(counts,default=0)<=1:
            m=sum(counts)//2
            best[m]=max(best[m],len(S))
    assert set(best)==set(range(4))
    for m in range(4):
        # The first shadow of any nonempty family of singletons is {empty set}.
        loss=(n-4)*len(shadow([1<<i for i in range(m)]))
        assert best[m]==n-1+m-loss
print("R025 independent calculation passed.")
