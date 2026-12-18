"""Verifies the exact tail-sum and truncated-expectation identities on all five-point laws with denominator ten."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def compositions(n, m):
    if m == 1:
        yield (n,)
        return
    for j in range(n + 1):
        for w in compositions(n - j, m - 1):
            yield (j,) + w

for w in compositions(10,5):
    for h in range(5):
        lhs=sum(min(i,h)*v for i,v in enumerate(w))
        assert lhs==sum(sum(w[j+1:]) for j in range(h))
print("R087 independent calculation passed.")
