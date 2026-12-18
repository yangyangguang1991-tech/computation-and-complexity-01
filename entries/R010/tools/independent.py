"""Checks the two exceptional diagonal amplitudes of the four-rotation witness and their positive squared gap."""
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

# Gaussian integer matrices, with the common scale of each factor suppressed.
I,X,Z,Y = [[1,0],[0,1]],[[0,1],[1,0]],[[1,0],[0,-1]],[[0,-1j],[1j,0]]
def pauli(a):
    return [[a[0][i//2][j//2]*a[1][i%2][j%2] for j in range(4)] for i in range(4)]
def mul(a,b):
    return [[sum(a[i][k]*b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
u = pauli([I,I])
for a in [(Y,I),(Z,X),(X,Y),(I,Z)]:
    p = pauli(a)
    u = mul([[2*(i==j)+1j*p[i][j] for j in range(4)] for i in range(4)],u)
v = [[x.conjugate() for x in row] for row in zip(*u)]
assert mul(u,v)==[[625*(i==j) for j in range(4)] for i in range(4)]
diag = []
for a in product([I,X,Z,Y],repeat=2):
    p = pauli(a)
    t = mul(mul(mul(p,u),p),v)
    w = sum(t[i][i] for i in range(4))/4
    assert w.imag==0 and w.real.is_integer()
    diag.append(int(w.real))
assert 81 in diag and -31 in diag
assert F(81**2-31**2,625**2)==F(224,15625)
print("R010 independent calculation passed.")
