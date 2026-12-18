"""Constructs binary factorizations for all Boolean tables of size at most three by three, including the zero table."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def rank(vectors):
    pivots = {}
    for x in vectors:
        while x:
            j = x.bit_length()
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)

for n,m in product(range(1,4),repeat=2):
    for A in product(range(1<<m),repeat=n):
        B=[]
        for row in A:
            if rank(B+[row])>len(B):
                B.append(row)
        lookup={0:0}
        for i,b in enumerate(B):
            lookup.update({v^b:x|(1<<i) for v,x in list(lookup.items())})
        # Pure X rows and pure Z columns commute within their respective families.
        C=[sum(((v>>j)&1)<<i for i,v in enumerate(B)) for j in range(m)]
        assert rank(A)==len(B)
        assert all((lookup[row]&C[j]).bit_count()%2==((row>>j)&1) for row in A for j in range(m))
print("R028 independent calculation passed.")
