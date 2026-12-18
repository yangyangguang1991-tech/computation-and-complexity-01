"""Computes the normalized fourth moment of diagonal Pauli coefficients for rank-one and complementary projectors through five qubits."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for n in range(1,6):
    d=2**n
    for x in range(d):
        phases=[(-1)**((x&z).bit_count()) for z in range(d)]
        assert sum(v**4 for v in phases)==d
        complement=[d*int(z==0)-w for z,w in enumerate(phases)]
        assert sum(v**4 for v in complement)==(d-1)**4+d-1
        if n==2:
            assert F(sum(v**4 for v in complement),d)==21
print("R057 independent calculation passed.")
