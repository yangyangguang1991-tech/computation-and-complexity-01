"""Enumerates a product distribution on commuting sets through five copies and verifies its pointwise inclusion probabilities."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def anti(a, b):
    return sum(bool(x and y and x != y) for x, y in zip(a, b)) % 2

def xor(a, b):
    return tuple(x ^ y for x, y in zip(a, b))

def rotate(p, a):
    return xor(p, a) if anti(p, a) else p

def value(p):
    return 3 ** p.count(0)

weights=(0,1,2,3)
for n in range(1,6):
    covered=Counter()
    for a in product(range(1,4),repeat=n):
        w=prod(weights[x] for x in a)
        states=list(product(*[(0,x) for x in a]))
        assert all(not anti(p,q) for p,q in combinations(states,2))
        for p in states:
            covered[p]+=w
    assert all(covered[p]==prod(weights[x] if x else 6 for x in p) for p in product(range(4),repeat=n))
print("R021 independent calculation passed.")
