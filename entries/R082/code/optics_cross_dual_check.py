"""Exact Gaussian Hermite l1 certificate for the exchange problem.

Run with Python 3.10 or later, e.g. python -I -B optics_cross_dual_check.py.
All inequalities use integer arithmetic or fractions. The finite spline
was discovered by floating point linear programming. No LP solver or
scientific package is used in this independent verification.
"""
from fractions import Fraction as Q
from math import factorial, isqrt, prod
import json

# g(x) = sum_i (a_i / C) (m_i / D - x)_+^p
p = 2
N = 8000
D, C = 1000, 100000000
KNOTS = [
    (1295, 1216789994),
    (1291, -608526288),
    (1281, -185382484),
    (1267, -95626454),
    (1249, -129267451),
    (1226, -34337430),
    (1201, -48204963),
    (1172, -18159694),
    (1139, -40388198),
    (1023, -40523424),
    (880, -12360749),
    (826, -9451830),
    (712, -5168348),
    (650, -3201714),
    (520, -3402428),
    (451, -1953080),
    (379, -2263),
    (228, 4565),
    (68, 2601723),
    (-16, 4010625),
    (-102, 3543037),
    (-191, 1358237),
    (-281, 2224516),
    (-374, 3586137),
    (-470, 366399),
    (-667, -3459319),
    (-769, 2838150),
    (-874, -5020077),
    (-980, 6250948),
    (-1089, -28158279),
    (-1200, 39246948),
    (-1313, -37602281),
    (-1428, 33668306),
    (-1545, -9305742),
    (-1665, 2277756),
    (-1786, -4115562),
    (-1910, -203074),
    (-2036, -13528427),
    (-2163, -20122844),
    (-2293, -20765139),
    (-2425, -38969678),
    (-2559, -33245984),
    (-2695, -31602986),
    (-2833, -37896947),
    (-2973, -39044863),
    (-3114, -12938149),
    (-3404, 184517259),
    (-3552, 417721940),
    (-3702, 1341074211),
    (-3854, -2843187742),
    (-4007, 866097812),
    (-4163, 78820424),
    (-4480, 209202975),
    (-4804, -37220727),
    (-4970, -1448593989),
    (-5137, -1524737716),
    (-5306, -1769788149),
    (-5476, -6548607425),
    (-5824, -19947116032),
    (-6000, 25662164428)
]
# B is the fixed point scale for all interval endpoints.
B = 10**24


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def ceil_div(a, b):
    return -(-a // b)


def atan_partial(q, n):
    return sum(Q((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(n+1))


# The two Machin bounds use the alternating series for arctan(1/q).
pi_lo = 16*atan_partial(5, 25) - 4*atan_partial(239, 8)
pi_hi = 16*atan_partial(5, 26) - 4*atan_partial(239, 9)
phi0 = Q("0.39894228040143267793994605993438")
phi1 = phi0 + Q(1, 10**32)
require(2*pi_hi*phi0**2 < 1 < 2*pi_lo*phi1**2, "normalizer")


def scaled(bounds):
    lo, hi = bounds
    require(lo <= hi, "reversed interval")
    return int(lo*B // 1), int(-(-hi*B // 1))


def affine(s, a, t, b):
    """Interval enclosure of s*a+t*b for real scalars s,t."""
    return (min(s*a[0], s*a[1]) + min(t*b[0], t*b[1]),
            max(s*a[0], s*a[1]) + max(t*b[0], t*b[1]))


def enclosure(m):
    x = Q(m, D)
    # The alternating remainders have decreasing terms after index 128.
    z = -x*x/2
    require(abs(z) <= 20, "Taylor range")
    terms = [Q(1)]
    for j in range(1, 130):
        terms.append(terms[-1]*z/j)
    u = [t/(2*j+1) for j, t in enumerate(terms)]
    phi = (phi0*sum(terms), phi1*sum(terms[:-1]))
    integral = (phi0*sum(u), phi1*sum(u[:-1]))
    half = (Q(1, 2), Q(1, 2))
    cdf = affine(1, half, x, integral)
    moments = [cdf, affine(x, cdf, 1, phi)]
    for j in range(2, p+1):
        moments.append(affine(x, moments[-1], j-1, moments[-2]))
    require(phi[0] > 0 and cdf[0] > 0, "positive density and tail")
    return scaled(phi), [scaled(y) for y in moments]


def knot_sum(values, bounds):
    lo = hi = 0
    for v, (s, t) in zip(values, bounds):
        lo += min(v*s, v*t)
        hi += max(v*s, v*t)
    return lo, hi


def coeff_intervals():
    # rlo and rhi enclose B*sqrt(n!)*D^max(0,n-p-1). The update uses integer square roots.
    rlo = rhi = B
    # For n>p, H_i is D^j He_j(m_i/D), j=n-p-1. All H_i are integers.
    prev = [0]*len(KNOTS)
    H = [1]*len(KNOTS)
    for n in range(N+1):
        if n:
            root = isqrt(n*B*B)
            step = D if n>p+1 else 1
            rlo = rlo*(root*step) // B
            rhi = ceil_div(rhi*((root+1)*step), B)
        if n <= p:
            base = [v[p-n] for v in moments]
            lo, hi = knot_sum(weights, base)
            factor = (-1)**n * factorial(p)//factorial(p-n)
        else:
            j = n-p-1
            lo, hi = knot_sum((a*h for a, h in zip(weights, H)), densities)
            factor = (-1)**(p+1)*factorial(p)
            prev, H = H, [m*h - j*D*D*r for m, h, r in zip(points, H, prev)]
        lo, hi = sorted((lo*factor, hi*factor))
        if n == 0:
            require(lo > 0, "nonpositive g0")
        low_abs = 0 if lo <= 0 <= hi else min(abs(lo), abs(hi))
        high_abs = max(abs(lo), abs(hi))
        yield (B*low_abs//(C*rhi), ceil_div(B*high_abs, C*rlo))


def derivative_energy():
    # V = ||g^(p)||_2^2 = (p!/C)^2 sum_{i,j} a_i a_j Phi(min(x_i,x_j)).
    # Return an upper bound multiplied by B^2.
    total = 0
    for i, x in enumerate(points):
        for j, y in enumerate(points):
            lo, hi = moments[i if x <= y else j][0]
            v = weights[i]*weights[j]
            total += max(v*lo, v*hi)
    return ceil_div(B*factorial(p)**2*total, C*C)


def falling(n, j):
    return prod(range(n-j+1, n+1))


def decimal(t):
    return f"{t // B}.{t % B:024d}"


def verify():
    require(p >= 2 and N >= p, "wrong order or cutoff")
    rows = list(coeff_intervals())
    v = derivative_energy()
    low_energy = sum(falling(n, p)*rows[n][0]**2 for n in range(p, N+1))
    require(v >= low_energy, "inconsistent energy bounds")
    # Bessel on g^(p), then Cauchy-Schwarz with the reciprocal falling factorial.
    tail_squared = ceil_div(v-low_energy, (p-1)*falling(N, p-1))
    tail = isqrt(tail_squared)+1
    finite = sum(hi for lo, hi in rows[1:])
    margin = rows[0][0]-finite-tail
    require(margin > 0, ("l1 gap", margin, finite, tail))
    return {
        "status": "pass",
        "spline_order": p,
        "spline_knots": len(points),
        "max_knot": str(Q(max(points), D)),
        "last_explicit_index": N,
        "g0_lower": decimal(rows[0][0]),
        "finite_l1_upper_excluding_zero": decimal(finite),
        "tail_l1_upper": decimal(tail),
        "nonzero_l1_upper": decimal(finite+tail),
        "gap_lower": decimal(margin),
    }


if __name__ == "__main__":
    points, weights = zip(*KNOTS)
    densities, moments = zip(*(enclosure(m) for m in points))
    print(json.dumps(verify(), indent=2, sort_keys=True))
