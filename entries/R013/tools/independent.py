"""Checks the Pauli realization of every properly three-colored graph on up to four vertices."""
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

def graphs(n):
    edges = list(combinations(range(n), 2))
    for mask in range(1 << len(edges)):
        yield [e for j, e in enumerate(edges) if mask >> j & 1]

for n in range(1,5):
    for edges in graphs(n):
        for c in product(range(1,4), repeat=n):
            if any(c[i]==c[j] for i,j in edges):
                continue
            rows=[tuple(c[i] if i in e else 0 for e in edges)+tuple(int(i==j) for j in range(n)) for i in range(n)]
            assert len(set(rows))==n
            for i,j in combinations(range(n),2):
                assert anti(rows[i],rows[j])==int((i,j) in edges)
print("R013 independent calculation passed.")
