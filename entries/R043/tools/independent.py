"""Checks the period arithmetic, layer assignments and memory caps for the two four-site schedules."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

from math import lcm
for periods,h in [((162,144,216,12),3),((162,108,72,48),4)]:
    assert lcm(*periods)==6**4
    assert max(periods)<=6**h
    assert all(1296%p==0 and p%6==0 for p in periods)
    assert all(any(d%p for p in periods) for d in range(1,1296))
assert 162+144+216+12==534 and 162+108+72+48==390
# Injection into length-three histories and parity would require 81 <= 27.
assert 162//2>3**3 and 3*2**3<16*3
print("R043 independent calculation passed.")
