"""Checks exact equality of the two-error product set and the radius-four Pauli ball through six qubits."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for q in [2,4]:
    for n in range(1,7):
        allp=list(product(range(q),repeat=n))
        E=[p for p in allp if n-p.count(0)<=2]
        pairs={tuple(x^y for x,y in zip(a,b)) for a,b in product(E,repeat=2)}
        assert pairs=={p for p in allp if n-p.count(0)<=4}
print("R104 independent calculation passed.")
