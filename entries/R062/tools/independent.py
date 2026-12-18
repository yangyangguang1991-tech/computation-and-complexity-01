"""Checks all binary quadratic two-input products and all ternary quadratic three-input products by projective interpolation."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for q,s in ((2,2),(3,3)):
    # Degree bound s=q. Infinity records the leading coefficient.
    polys=list(product(range(q),repeat=2))
    def evaluation(c):
        return tuple(sum(x*t**i for i,x in enumerate(c))%q for t in range(q))+(c[-1],)
    table={evaluation(c):c for c in product(range(q),repeat=s+1)}
    assert len(table)==q**(s+1)
    for factors in product(polys,repeat=s):
        y=tuple(prod(a)%q for a in zip(*map(evaluation,factors)))
        c=[1]
        for a,b in factors:
            c=[(a*x+b*z)%q for x,z in zip(c+[0],[0]+c)]
        assert tuple(c)==table[y]
        # x^2+x+1 over F2 and x^2+1 over F3 are irreducible.
        assert all((t*t+int(q==2)*t+1)%q for t in range(q))
print("R062 independent calculation passed.")
