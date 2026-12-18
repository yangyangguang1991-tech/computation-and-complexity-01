"""Enumerates all ternary column tuples through dimension three and checks the product law and defect bound."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for m in range(1,4):
    vectors=list(product(range(3),repeat=m))
    # Only the span matters for the next column.
    states=Counter({frozenset([vectors[0]]):1})
    for w in range(1,m+1):
        new=Counter()
        for U,c in states.items():
            for v in vectors:
                W=frozenset(tuple((x+t*y)%3 for x,y in zip(u,v)) for u in U for t in range(3))
                new[W]+=c
        states=new
        good=sum(c for U,c in states.items() if len(U)==3**w)
        assert sum(states.values())==3**(m*w)
        p=F(good,3**(m*w))
        assert p==prod(1-F(1,3**i) for i in range(m-w+1,m+1))
        assert p>1-F(1,2*3**(m-w))
print("R046 independent calculation passed.")
