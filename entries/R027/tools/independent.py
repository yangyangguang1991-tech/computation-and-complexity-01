"""Checks the Walsh obstruction and the exact balance criterion by enumerating occupation numbers over two and four labels."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def compositions(n, m):
    if m == 1:
        yield (n,)
        return
    for j in range(n + 1):
        for w in compositions(n - j, m - 1):
            yield (j,) + w

for q in (2,4):
    for m in range(2,19,2):
        found=False
        for v in compositions(m,q):
            load=[sum(x*(x-1)//2 for x in v)]
            load += [sum(v[i]*v[i^d] for i in range(q))//2 for d in range(1,q)]
            if len(set(load))==1:
                found=True
                for c in range(1,q):
                    z=sum(x*(-1)**((i&c).bit_count()) for i,x in enumerate(v))
                    assert z*z==m
        assert found==(isqrt(m)**2==m and isqrt(m)%q==0)
print("R027 independent calculation passed.")
