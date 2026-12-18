"""Integer Bellman bounds and rational interval comparisons for R048.

Requires Python 3.11+ and NumPy. Values of A and J are stored in units
of 1/D**2. The only transcendental comparisons use rational enclosures.
"""
from fractions import Fraction as F
import json
import numpy as np

D = 100000
U = D * D


def recurrence():
    c = np.arange(520, dtype=np.int64)
    c = c * (c - 1) // 2
    A = np.zeros((520, 31), dtype=np.int64)
    A[1] = U // 2
    slope = np.zeros_like(A)
    J = [F(0), F(1, 2)]
    i = np.arange(31, dtype=np.int64)
    for s in range(2, 520):
        # The two smaller parts determine a proper unordered split.
        a = np.arange(s // 3 + 1, dtype=np.int64)
        start = np.maximum(a, 1)
        count = (s - a) // 2 - start + 1
        a = np.repeat(a, count)
        b = np.arange(len(a)) + np.repeat(start - np.cumsum(count) + count, count)
        d = s - a - b
        assert 0 <= a.min() and np.all(a <= b) and np.all(b <= d) and d.max() < s
        pairs = c[a] + c[b] + c[d]
        r = (D * i + 5 * s) // (10 * s)
        slope[s] = 2 * r * c[s]
        bonus = 3 * r**2
        best = np.full(31, 101 * U, dtype=np.int64)
        for z in r[0 if s <= 75 else 12:21]:
            # With r*k <= 3.003 and z*s <= 2.003, these products
            # and the three-part sums are far below the int64 limit.
            assert r[-1] * s <= 300300 and z * s <= 200300
            v = (A[:s] - z * slope[:s]).min(axis=1)
            v[1:] += U
            y = v[a] + v[b] + v[d]
            maximum = np.array([(y + f * pairs).max() for f in bonus])
            proper = (z*z*c[s] + np.maximum(maximum, 0) + 2) // 3
            full = (U + (z*z + bonus - 2*z*r)*c[s] + 1) // 2
            best = np.minimum(best, np.maximum(proper, full))
        assert 0 <= best.min() <= best.max() <= 100 * U
        A[s] = best
        q, h = divmod(s, 3)
        balanced = (3-h)*c[q] + h*c[q+1]
        J.append(F(int((best - r*r*balanced).min()), U))
    return J


def log_interval(x):
    x, u = F(x), F(0)
    assert 1 <= x
    while x > 3:
        x /= 3
        u += 1
    def series(y):
        t = (y-1)/(y+1)
        lower = 2*sum(t**(2*i+1)/(2*i+1) for i in range(30))
        return lower, lower + 2*t**61/(61*(1-t*t))
    lo, hi = series(x)
    a, b = series(F(3))
    return lo+u*a, hi+u*b


def exp_interval(x):
    assert 0 <= x <= 27
    u = -x/32
    t = z = F(1)
    for j in range(1, 22):
        t *= u/j
        z += t
    # The Taylor remainder for exp(-x/32) has alternating sign.
    lo, hi = z, z-t
    for _ in range(5):
        lo, hi = F((lo*lo*10**26)//1, 10**26), F(-((-hi*hi*10**26)//1), 10**26)
    return lo, hi


def run():
    J = recurrence()
    l3, u3 = log_interval(3)
    a, b = F(233,1000), F(24,1000)
    m1, i = min((log_interval(k)[0]/u3 + a - J[k], k) for k in range(170,520))
    m2, j = min(((log_interval(520)[0]+F(3*k,520)-1)/u3+a-J[k]-int(k>0),k)
                for k in range(170))
    assert (i,j) == (405,159) and m1 > F(268,10**6) and m2 > F(517,10**5)
    def margin(x):
        return sum(1-exp_interval(x*F(3)**(-h))[1]-int(h<=0)
                   for h in range(-2,10))-F(1,2**26)-log_interval(x)[1]/l3-b-F(1,2048)
    grid = min(margin(F(i,16)) for i in range(16,49))
    assert grid > F(63,100000) and (a-b)*u3 < log_interval(F(126,100))[0]
    assert 1-log_interval(2/l3)[1]-a*u3 > log_interval(F(115,100))[1]
    def hit(h):
        d = abs(h)
        p = F(1)
        for k in range(1,23):
            p *= 1-F(1,3**(d+k))
        p -= F(1,2*3**(d+22))
        total = p
        for r in range(1,5):
            p *= F(3,(3**r-1)*(3**(d+r)-1))
            total += p/3**r
        return total*min(1,F(3)**(-h))
    L = sum(1-(1-hit(h))**2-int(h<=0) for h in range(-10,20))-F(1,32*3**20)
    x = F(2*10683388,10**7)
    R = sum(1-exp_interval(x*F(3)**(-h))[0]-int(h<=0) for h in range(-2,20))+x/(2*3**19)
    assert L-R > F(18757,10**12)
    return dict(rows=519, minimizers=[i,j], lower_margins=[float(y) for y in [m1,m2,grid,L-R]])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print(json.dumps(run(), indent=2))
