"""Enumerates edge subdivisions in all labeled graphs on up to five vertices and recomputes independence numbers."""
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

def independent(n, edges):
    return max(m.bit_count() for m in range(1 << n)
               if all(not (m >> u & m >> v & 1) for u, v in edges))

for n in range(2,6):
    for edges in graphs(n):
        a=independent(n,edges)
        for i,(u,v) in enumerate(edges):
            new=edges[:i]+edges[i+1:]+[(u,n),(n,n+1),(n+1,v)]
            assert independent(n+2,new)==a+1
print("R014 independent calculation passed.")
