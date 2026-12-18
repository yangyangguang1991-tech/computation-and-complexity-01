"""Constructs a four-outcome independent-set distribution for every feasible half-integral vector on at most four vertices."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def graphs(n):
    edges = list(combinations(range(n), 2))
    for mask in range(1 << len(edges)):
        yield [e for j, e in enumerate(edges) if mask >> j & 1]

for n in range(1,5):
    for E in graphs(n):
        for v in product(range(3),repeat=n):
            if any(v[i]+v[j]>2 for i,j in E):
                continue
            states=[{i for i,x in enumerate(v) if x==2 or (x==1 and i==j)} for j in range(4)]
            assert not any(i in t and j in t for i,j in E for t in states)
            assert all(sum(i in t for t in states)==x*x for i,x in enumerate(v))
print("R018 independent calculation passed.")
