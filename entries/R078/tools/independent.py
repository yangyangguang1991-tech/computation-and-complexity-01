"""Checks the derivative truncation and noise balance at rational step sizes for orders one through five."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for J,m in product(range(1,6),range(2,11)):
    if m<=J:
        continue
    for k in range(2,10):
        h=F(1,k)
        eps=h**(m-J)
        T=k**(2*m)
        assert h**(-2*J)/T==eps*eps
        assert T**(m-J)*eps**(2*m)==1
print("R078 independent calculation passed.")
