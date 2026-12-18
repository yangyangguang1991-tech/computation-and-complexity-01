"""Exact certificates for two unrestricted three-symbol Markov schedules.

Run with Python 3.10+ and its standard library. All sign decisions are over
the real algebraic field Q(s), where s is the positive cube root of 5.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, lcm, prod
import json


class Cubic:
    """The integer a+b*s+c*s^2 in the real embedding of Z[s]."""

    __slots__ = ("a", "b", "c")

    def __init__(self, a=0, b=0, c=0):
        self.a, self.b, self.c = a, b, c

    def __add__(self, other):
        if isinstance(other, int):
            return Cubic(self.a + other, self.b, self.c)
        return Cubic(self.a + other.a, self.b + other.b, self.c + other.c)

    __radd__ = __add__

    def __neg__(self):
        return Cubic(-self.a, -self.b, -self.c)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            return Cubic(self.a * other, self.b * other, self.c * other)
        a, b, c = self.a, self.b, self.c
        d, e, f = other.a, other.b, other.c
        return Cubic(a*d + 5*(b*f+c*e), a*e+b*d+5*c*f, a*f+b*e+c*d)

    __rmul__ = __mul__


S = Cubic(0, 1, 0)


@lru_cache(None)
def enclosure(places):
    den = 10**places
    left, right = den, 2*den
    while right-left > 1:
        mid = (left+right)//2
        if mid**3 < 5*den**3:
            left = mid
        else:
            right = mid
    assert left**3 < 5*den**3 < right**3
    return left, right, den


def sign(value):
    a, b, c = value.a, value.b, value.c
    if b == c == 0:
        return (a > 0) - (a < 0)
    places = 24
    while True:
        lo, hi, d = enclosure(places)
        linear = (b*lo*d, b*hi*d)
        square = (c*lo*lo, c*hi*hi)
        if a*d*d + min(linear) + min(square) > 0:
            return 1
        if a*d*d + max(linear) + max(square) < 0:
            return -1
        places *= 2  # s has irreducible polynomial X^3-5.


@lru_cache(None)
def bernstein_transform(degree):
    """Integer multiple of the map from values at 0,...,n to controls on [0,1]."""
    rows = [[Fraction(0) for _ in range(degree+1)] for _ in range(degree+1)]
    for i in range(degree+1):
        poly = [1]
        denominator = 1
        for j in range(degree+1):
            if i == j:
                continue
            new = [0]*(len(poly)+1)
            for k, coeff in enumerate(poly):
                new[k] -= j*coeff
                new[k+1] += coeff
            poly = new
            denominator *= i-j
        for k in range(degree+1):
            rows[k][i] = sum(Fraction(poly[r]*comb(k,r), denominator*comb(degree,r))
                             for r in range(k+1))
    common = lcm(*(x.denominator for row in rows for x in row))
    return [[int(x*common) for x in row] for row in rows]


def fibers(shape, axis):
    width = shape[axis]
    stride = prod(shape[axis+1:])
    for block in range(0, prod(shape), width*stride):
        for offset in range(stride):
            yield [block+offset+k*stride for k in range(width)]


def controls(samples, shape):
    values = list(samples)
    for axis, size in enumerate(shape):
        transform = bernstein_transform(size-1)
        out = [None]*len(values)
        for idx in fibers(shape, axis):
            line = [values[i] for i in idx]
            for i, row in zip(idx, transform):
                out[i] = sum((x*w for x,w in zip(line,row) if w), Cubic())
        values = out
    return values


def split(values, shape, axis):
    left, right = [None]*len(values), [None]*len(values)
    n = shape[axis]-1
    for idx in fibers(shape, axis):
        layer = [values[i] for i in idx]
        for level in range(n+1):
            scale = 1 << (n-level)
            left[idx[level]] = layer[0]*scale
            right[idx[n-level]] = layer[-1]*scale
            layer = [a+b for a,b in zip(layer,layer[1:])]
    return left, right


@lru_cache(None)
def faces(shape):
    points = list(product(*(range(k) for k in shape)))
    result = []
    for face in product((-1,0,1), repeat=len(shape)):
        ids = [j for j,p in enumerate(points) if all(
            f == -1 or p[i] == f*(shape[i]-1) for i,f in enumerate(face))]
        result.append((face,ids))
    return result


def certify(polys, shape, allowed):
    """Cover all relative cell interiors, including lower-dimensional faces."""
    stats, depths, leaves = Counter(), Counter(), []
    def visit(items, box, path):
        depth = len(path)
        for which, values in enumerate(items):
            signs = []
            for v in values:
                s = sign(v)
                if s < 0:
                    break
                signs.append(s)
            else:
                for face, ids in faces(shape):
                    if any(signs[i] for i in ids):
                        continue
                    fixed = tuple(None if f == -1 else box[i][f] for i,f in enumerate(face))
                    if not allowed(fixed):
                        break
                else:
                    stats[which] += 1
                    depths[depth] += 1
                    leaves.append([path,which])
                    return
        if depth >= 45:
            raise ArithmeticError(f"Uncertified box {box}")
        axis = depth % len(shape)
        branches = [split(p,shape,axis) for p in items]
        lo, hi = box[axis]
        mid = (lo+hi)/2
        for side, interval in enumerate(((lo,mid),(mid,hi))):
            new_box = box[:axis] + (interval,) + box[axis+1:]
            visit([p[side] for p in branches],new_box,path+str(side))
    visit(polys, ((Fraction(0),Fraction(1)),)*len(shape), "")
    return dict(leaves=sum(depths.values()), max_depth=max(depths),
                polynomial_counts=dict(sorted(stats.items())), partition=leaves)


def edge_weights(kind, x):
    return (1-x,x,0) if kind == "hold" else (0,x,1-x)


def characteristic(a):
    """Ascending coefficients by exact integer traces and Newton identities."""
    n = len(a)
    power = a
    traces, coeff = [], [1]
    for k in range(1,n+1):
        traces.append(sum(power[i][i] for i in range(n)))
        num = -sum(coeff[k-i]*traces[i-1] for i in range(1,k+1))
        assert num % k == 0
        coeff.append(num//k)
        if k < n:
            cols = list(zip(*a))
            power = [[sum(i*j for i,j in zip(row,col)) for col in cols] for row in power]
    return list(reversed(coeff))


def edge_coefficients(kinds, p, q):
    wp, wq = (edge_weights(kind,x) for kind,x in zip(kinds,(p,q)))
    alive = list(product(range(3),repeat=2))[1:]
    a = [[2*wp[(j-i)%3]*wq[(l-k)%3] for j,l in alive] for i,k in alive]
    coeff = characteristic(a)
    powers = [Cubic(1)]
    for _ in range(8):
        powers.append(powers[-1]*S)
    # Negative Taylor coefficients of det((s+X)I-2B).
    return [-sum((powers[r-h]*(coeff[r]*comb(r,h)) for r in range(h,9)), Cubic())
            for h in range(8)]


def edge_case(kinds):
    shape = (9,9)
    samples = [edge_coefficients(kinds,p,q) for p,q in product(range(9),repeat=2)]
    polys = [controls(col,shape) for col in zip(*samples)]
    def clock(kind,x):
        return x == 1 or (kind == "move" and x == 0)
    def allowed(pt):
        p,q = pt
        return (clock(kinds[0],p) and q == Fraction(1,2)
                or clock(kinds[1],q) and p == Fraction(1,2))
    return certify(polys,shape,allowed)


def mixed_value(band, i, j, q):
    """Scaled cleared numerator, evaluated exactly at integer interpolation nodes."""
    u10 = -5 + 13*i
    c6 = 3*S
    t6 = (-3+(S+1)*j) if band == 1 else (S-2+(2*S+2)*j)
    d6 = ((6+2*t6) if band == 1 else (c6-t6))*q
    def parts(y6):
        az = 10*c6-u10*y6
        bz = (10-u10)*y6
        e = 10*(c6-y6)
        den = 3*az*az+bz*bz
        return den, den+6*az*e, e*den
    _, n1, m1 = parts(6)
    da, na, ma = parts(t6+d6)
    db, nb, mb = parts(t6-d6)
    if band == 1:
        return -2*n1*ma*mb-3*na*m1*mb-nb*m1*ma
    et = 10*(c6-t6)
    return -2*n1*et*(1-q*q)*da*db-3*na*m1*(1+q)*db-nb*m1*(1-q)*da


def mixed_case(band):
    shape = (7,7,7)
    vals = [mixed_value(band,*p) for p in product(range(7),repeat=3)]
    poly = controls(vals,shape)
    return certify([poly],shape,lambda pt: band == 1 and pt[0] == pt[1] == 0)


def main():
    edges = {f"{a}_{b}":edge_case((a,b)) for a,b in
             (("hold","hold"),("hold","move"),("move","move"))}
    mixed = {str(b):mixed_case(b) for b in (1,2)}
    return dict(algebraic_constant="s = positive real root of s^3=5; optimum s/2",
                edge_certificates=edges, mixed_certificates=mixed)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
