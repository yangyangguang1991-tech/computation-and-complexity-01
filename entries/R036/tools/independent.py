"""Checks the closing-transition bounds and cyclic invariance for every binary path through length seven."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for a,b in product((F(1,5),F(1,2),F(4,5)),repeat=2):
    K=((1-a,a),(b,1-b))
    pi=(b/(a+b),a/(a+b))
    eta=min(a,b,1-a,1-b)
    assert all(sum(pi[i]*K[i][j] for i in (0,1))==pi[j] for j in (0,1))
    for n in range(1,8):
        total=0
        for p in product(range(2),repeat=n):
            inner=prod(K[x][y] for x,y in zip(p,p[1:]))
            path=pi[p[0]]*inner
            total+=path
            closed=inner*K[p[-1]][p[0]]
            assert eta*path<=closed<=path/eta
            q=p[1:]+p[:1]
            assert closed==prod(K[q[i-1]][q[i]] for i in range(n))
        assert total==1
print("R036 independent calculation passed.")
