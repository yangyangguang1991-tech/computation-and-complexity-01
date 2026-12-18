"""Propagates every full-support Pauli input through the three- and four-qubit circuit witnesses."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def anti(a, b):
    return sum(bool(x and y and x != y) for x, y in zip(a, b)) % 2

def xor(a, b):
    return tuple(x ^ y for x, y in zip(a, b))

def rotate(p, a):
    return xor(p, a) if anti(p, a) else p

def value(p):
    return 3 ** p.count(0)

for word,expected,path in [
    ("XXI ZIX IZZ XXI",99,False),
    ("XXI IZX ZXI IYZ XXI",99,True),
    ("IYYI YZII IIXY IYYI ZXII IIZZ IYYI",449,True)]:
    axes = [tuple("IXZY".index(c) for c in s) for s in word.split()]
    n = len(axes[0])
    for a in axes:
        i,j = [i for i,v in enumerate(a) if v]
        assert not path or j == i + 1
    images = set()
    for p in product(range(1,4),repeat=n):
        for a in axes:
            p = rotate(p,a)
        images.add(p)
    assert len(images)==3**n
    assert sum(map(value,images))==expected
print("R005 independent calculation passed.")
