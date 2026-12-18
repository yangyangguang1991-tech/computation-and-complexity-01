"""Enumerates the binary six-column witness and every projection onto two columns."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

cols=[1,1,2,2,3,3]
rows=[[(x&c).bit_count()%2 for c in cols] for x in range(4)]
counts=Counter(len({(r[i],r[j]) for r in rows}) for i,j in combinations(range(6),2))
assert counts=={2:3,4:12}
assert F(sum(x*y for x,y in counts.items()),60)==F(5,6)+F(1,15)==F(9,10)
print("R047 independent calculation passed.")
