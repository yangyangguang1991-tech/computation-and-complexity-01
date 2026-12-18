"""Checks both syndrome counts and the input sizes of the radius-three enumeration."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for n,k,q,count,bits in [(45,26,2,15226,19),(28,4,4,91939,24)]:
    assert bits==n-k
    assert sum(comb(n,i)*(q-1)**i for i in range(4))==count
    assert count<2**bits
assert 2**19==524288 and 2**24==16777216
print("R106 independent calculation passed.")
