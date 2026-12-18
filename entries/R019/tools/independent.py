"""Verifies both dominant replacement inequalities and enumerates the threshold envelope at the two stated breakpoints."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

assert 2**7>3**4 and 36**7>7**7*9**5
for t,ans in [(F(1,3),9),(F(2,9),F(1296,49))]:
    vals=[(F(36,7)**h*9**l,h,l) for h in range(10) for l in range(10)
          if F(2,9)**h*F(1,9)**l>=t*t]
    assert max(vals)[0]==ans and max(vals)[2]<5
print("R019 independent calculation passed.")
