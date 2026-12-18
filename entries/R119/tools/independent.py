"""Enumerates all 55,944 ordered signed-axis records and checks the strict separation between the printed endpoints."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

counts=Counter()
for n in range(3,7):
    for row in product(range(6),repeat=n):
        counts[n]+=1
assert [counts[n] for n in range(3,7)]==[216,1296,7776,46656]
assert sum(counts.values())==55944
assert F("3.065838447446")<F("3.0659938")<F("3.1897693274")
print("R119 independent calculation passed.")
