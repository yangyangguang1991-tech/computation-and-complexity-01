"""Checks the finite-difference score for corner derivatives of Bernstein polynomials through degree ten."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for T in range(1,11):
    for J in range(1,T+1):
        for k in range(T+1):
            coef=0 if k>J else comb(T,k)*comb(T-k,J-k)*(-1)**(J-k)
            score=0 if k>J else factorial(T)//factorial(T-J)*comb(J,k)*(-1)**(J-k)
            assert score==factorial(J)*coef
print("R076 independent calculation passed.")
