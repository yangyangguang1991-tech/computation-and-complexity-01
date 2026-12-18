"""Enumerates all two-site measurement schedules with up to four rows, both with and without the joint readout."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

A={"XI","IX","ZI","IZ","XX","XZ","ZX"}
S=A|{"ZZ"}
rows=[{a+b,a+"I","I"+b} for a,b in product("XZ",repeat=2)]
joint={"XZ","ZX"}
for enabled in [False,True]:
    family=rows+([joint] if enabled else [])
    def optimum(T):
        return min(k for k in range(1,5) for r in combinations(family,k) if T<=set.union(*r))
    assert optimum(A)==3
    assert optimum(S)==4-int(enabled)
    for k in range(5):
        for r in combinations(family,k):
            C=set().union(*r)
            if A<=C:
                assert S<=C|rows[-1]
print("R023 independent calculation passed.")
