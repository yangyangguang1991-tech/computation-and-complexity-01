"""Checks the expected residual under independent block shifts by enumerating all shift tuples on small cyclic examples."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for s,m in product(range(1,4),range(2,6)):
    targets=list(product(range(m),repeat=s))
    total=0
    for offsets in product(range(m),repeat=s+1):
        # Each block misses one coordinate slice. Dependence across targets is allowed.
        total+=sum(all(x[i%s]==a for i,a in enumerate(offsets)) for x in targets)
    assert F(total,m**(s+1))==F(1,m)
print("R113 independent calculation passed.")
