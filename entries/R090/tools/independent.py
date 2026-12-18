"""Tests multiplicativity of the interior Chernoff coefficient at one half for products with zero probabilities."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

# Square roots of the probabilities are rational.
pairs=[((3,4,0),(0,4,3)),((3,0,4),(4,0,3)),((0,0,5),(0,3,4))]
for n in range(1,5):
    for factors in product(pairs,repeat=n):
        s=sum(prod(a[j]*b[j] for (a,b),j in zip(factors,I)) for I in product(range(3),repeat=n))
        assert s==prod(sum(x*y for x,y in zip(a,b)) for a,b in factors)
print("R090 independent calculation passed.")
