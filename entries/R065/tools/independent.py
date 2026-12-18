"""Directly counts the matching settings and the total inverse-coverage weight through five sites."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for n in range(1,6):
    hits=Counter()
    for a in product(range(1,4),repeat=n):
        hits.update(product(*[(0,x) for x in a]))
    assert len(hits)==4**n
    assert all(v==3**w.count(0) for w,v in hits.items())
    assert sum(F(3**n,c) for c in hits.values())-1==10**n-1
print("R065 independent calculation passed.")
