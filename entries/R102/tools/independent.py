"""Counts joint eigenspaces of the commuting bit-flip generators in the Walsh basis through ten qubits."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for n in range(1,11):
    eig=Counter(tuple((-1)**((x>>i)&1) for i in range(n)) for x in range(2**n))
    assert len(eig)==2**n and set(eig.values())=={1}
assert 2**15//16==2048
print("R102 independent calculation passed.")
