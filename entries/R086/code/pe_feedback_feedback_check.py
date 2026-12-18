"""Rigorous scalar checks for the feedback example. Python 3 standard library.

All interval endpoints are rational. Square root is enclosed by integer square
root at scale 10**40. No external data or floating point arithmetic is used.
"""
from fractions import Fraction as F
from math import isqrt
import json

SCALE = 10**40


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi

    @staticmethod
    def wrap(value):
        return value if isinstance(value, Interval) else Interval(value)

    def __add__(self, other):
        other = self.wrap(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-self.wrap(other))

    def __rsub__(self, other):
        return self.wrap(other) + (-self)

    def __mul__(self, other):
        other = self.wrap(other)
        endpoints = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(endpoints), max(endpoints))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.wrap(other)
        assert other.lo > 0
        return self * Interval(1 / other.hi, 1 / other.lo)

    def __rtruediv__(self, other):
        return self.wrap(other) / self


def sqrt(x):
    x = Interval.wrap(x)
    assert x.lo >= 0

    def floor_root(q):
        return isqrt(q.numerator * SCALE**2 // q.denominator)

    return Interval(F(floor_root(x.lo), SCALE), F(floor_root(x.hi)+1, SCALE))


def sq(x):
    return x*x


def between(x, lower, upper):
    assert F(lower) < x.lo and x.hi < F(upper)


def decimal_enclosure(x, places=15):
    unit = 10**places

    def show(n):
        sign = '-' if n < 0 else ''
        i, j = divmod(abs(n), unit)
        return sign + str(i) + '.' + str(j).zfill(places)

    return [show(x.lo * unit // 1), show(-(-x.hi * unit // 1))]


def verify():
    x, y, d = map(Interval, ('0.887709', '0.767709', '0.319107'))
    c0, c1 = 2*x-1, 2*y-1
    s0, s1 = sqrt(1-sq(c0)), sqrt(1-sq(c1))
    c = (d*s1*c0+s0*c1)/(s0+d*s1)
    s = sqrt(1-sq(c))
    assert 0 < c1.lo < c.lo <= c.hi < c0.hi < 1
    a0, a1 = 1+s-c*c0, 1+s-c*c1
    T = 1/(s*(1/a0+3/a1))
    p, q = s*T/a0, s*T/a1
    between(T, '0.44996711088', '0.44996711090')
    between(p, '0.27008963', '0.27008965')
    between(q, '0.24330345', '0.24330346')

    g0, g1 = s*s0/(1-c*c0), s*s1/(1-c*c1)
    split = d*g1/(g0+d*g1)
    radius = (1-split)*g1*sqrt(1-sq(d))
    between(split, 0, 1)
    between(radius, 0, 1)

    w = y+(1-y)*sq(d)
    j = w-(1-w)/2
    h = sqrt(x*y)-d*sqrt((1-x)*(1-y))
    v = (1+j)/2
    gamma = Interval('0.18')
    # Gram spectrum off the two peripheral contrasts.
    det = (1-gamma)*(3*w-gamma)-3*sq(h)
    assert det.lo > 0 and (1-j-gamma).lo > 0 and (1-gamma).lo > 0
    assert w.lo > F(1, 2)
    W = q*(1+2*sqrt(w*(1-w)))
    between(W, '0.44102854593', '0.44102854595')
    between(T-W, '0.00893856493', '0.00893856497')

    def tangent(prior, value, tau):
        assert 0 < tau.lo <= tau.hi < 1
        b = sqrt(1-sq(tau))
        return prior*(1+b+tau*(1-2*value))/b

    tau0 = 2*w-1
    # With a peripheral label in this case, the bound equals W identically.
    pole = tangent(p, sq(h)/w+gamma, tau0)
    assert pole.hi < F('0.434')
    r = Interval('1.481412')
    t = Interval('0.669560')
    n = 1+2*r*h+sq(r)*v
    bounds = [
        tangent(p, sq(1+r*h)/n, t),
        tangent(q, sq(h+r*v)/n, t),
        tangent(q, sq(h+r*j)/n+gamma, t),
    ]
    assert max(a.hi for a in bounds) < F('0.44102854') < W.lo

    # Independent narrow bracket for the stationary point in the
    # four-label equal-prior benchmark.
    def polynomial(a):
        return 4+68*a-85*a*a-68*a*a*a

    l, u = F(0), F(1)
    for _ in range(120):
        z = (l+u)/2
        if polynomial(z) > 0:
            l = z
        else:
            u = z
    assert polynomial(l) > 0 > polynomial(u)
    z = Interval(l, u)
    uniform = (sqrt(1-sq(z))-sqrt(1-sq((8*z+1)/9)))/4
    between(uniform, '0.00883770176', '0.00883770177')
    assert (T-W-uniform).lo > F('0.00010086')
    data = {
        "pole_prior": p, "other_prior": q, "two_way": T, "one_way": W,
        "feedback_gain": T-W, "uniform_benchmark": uniform,
        "increase": T-W-uniform, "split": split, "first_radius": radius,
        "gram_minor": det, "missing_pole_bound": pole,
        "other_face_pole": bounds[0], "other_face_present": bounds[1],
        "other_face_missing": bounds[2],
    }
    return {key: decimal_enclosure(value) for key, value in data.items()}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run Python with assertions enabled.')
    print(json.dumps({"status": "passed", "intervals":verify()},
                     sort_keys=True, indent=2))
