"""Enumerates all Pauli perturbations through five sites and counts the extra flat directions at two and four sites."""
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

for n in range(1,6):
    def image(p):
        return rotate(rotate(p,(2,)*n),(1,)*n)
    rows = [image(p) for p in product(range(1,4), repeat=n)]
    flat = set()
    local = set()
    for a in product(range(4), repeat=n):
        if not any(a):
            continue
        d = sum(value(xor(p,a))-value(p) for p in rows if anti(a,p))
        assert d<=0
        if d==0:
            flat.add(a)
        if a.count(0)==n-1:
            local.update((a,image(a)))
    assert local <= flat
    assert len(flat) == [0,3,14,18,42,30][n]
    assert len(flat-local)=={2:4,4:18}.get(n,0)
print("R009 independent calculation passed.")
