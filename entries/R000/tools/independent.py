"""Checks the chain capacity and its maximizing index through 35 colors."""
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

def mid(k):
    return comb(k, k // 2)
capacity = {}
for k in range(3, 36):
    terms = [(r + 1) * mid(k - r) for r in range(k + 1)]
    assert max(terms) == 2 * mid(k - 1) == terms[1]
    capacity[k] = max(terms)
assert capacity[4] < 8 <= capacity[5]
for l in range(2, 17):
    n = comb(2*l + 1, l) + 1
    assert capacity[2*l] < n <= capacity[2*l+1]
    assert capacity[2*l-1] < n - 1
print("R000 independent calculation passed.")
