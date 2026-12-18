"""Classifies every positive-weight label at the rational threshold for lengths up to six, then checks the finite deficit."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

a=F(2*12*5,169)
b=F(12**2-5**2,169)
t=a*b
assert 12**2+5**2==169 and max(a**3,b**2)<t
for n in range(2,7):
    rows=[p for p in product([0,1,2],repeat=n) if prod((1,a,b)[x] for x in p)>=t]
    assert len(rows)==1+2*n+comb(n,2)+n*(n-1)
    m=n//2
    assert 4-F(4*(2*m+1),2*m+2)==F(2,m+1)>0
print("R022 independent calculation passed.")
