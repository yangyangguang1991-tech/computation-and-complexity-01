"""Exact interval checks for the Gaussian cutoffs 0.97 and 1.06.

Run with Python 3.10 or newer, without -O. Uses only the standard library.
The uniform convergence and operator construction are analytic.
"""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Run without -O so that assertions are checked.")


def atan_inv(n, last):
    return sum((-1)**j * F(1, (2*j + 1)*n**(2*j + 1)) for j in range(last + 1))


def report(label, x):
    print(f"{label} = {x}")


# Machin's identity follows from tan(4 atan(1/5))=120/119
# and tan(4 atan(1/5)-atan(1/239))=1, with the angle in (0, pi/2).
pi_lo = 16*atan_inv(5, 7) - 4*atan_inv(239, 4)
pi_hi = 16*atan_inv(5, 8) - 4*atan_inv(239, 3)
assert F("3.1415926") < pi_lo < pi_hi < F("3.1415927")
phi0_lo = F("0.39894227")
phi0_hi = F("0.39894229")
assert 2*pi_hi*phi0_lo**2 < 1 < 2*pi_lo*phi0_hi**2

# Gaussian absolute moments r_n = E|Z|^n/sqrt(n!).
def r2_upper(n):
    if n % 2 == 0:
        val = F(1)
        start = 0
    else:
        val = 2/pi_lo
        start = 1
    for j in range(start, n, 2):
        val *= F(j+1, j+2)
    return val


def term_half(n):
    return F(1, 2**n*factorial(n))


# At and after term 6, consecutive ratios are at most 1/14.
exp_half_upper = sum(term_half(j) for j in range(6)) + term_half(6)*F(14, 13)
assert exp_half_upper < F("1.65")
assert phi0_lo/F("1.65") > F("0.24")
assert F("0.02")*F("0.24") > F(1, 15**2)
assert (F("0.97") + F("0.99"))/2 == F("0.98")
assert 4 < factorial(3)*F("0.98")**2
assert 4 < factorial(4)*F("0.98")**2
assert max(r2_upper(5), r2_upper(6)) < F("0.584")**2
assert F("1.65")*F("0.584") < F("0.98")
print("0.97 window: all scalar inequalities passed.")


def normal_enclosures(x):
    # The alternating series through j=15 and j=14 give lower/upper bounds.
    t = [(-x*x/2)**j / factorial(j) for j in range(16)]
    u = [x*v/(2*j + 1) for j, v in enumerate(t)]
    assert x*x/2 < 1
    density = phi0_lo*sum(t), phi0_hi*sum(t[:-1])
    tail = F(1, 2) - phi0_hi*sum(u[:-1]), F(1, 2) - phi0_lo*sum(u)
    return density, tail


def enclosed(x, m, p):
    (m0, m1), (p0, p1) = normal_enclosures(x)
    assert m[0] < m0 < m1 < m[1]
    assert p[0] < p0 < p1 < p[1]


a, b, delta = F("1.06"), F("1.088"), F("0.007")
ma = (F("0.2274696"), F("0.2274697"))
mb = (F("0.2207309"), F("0.2207311"))
pa = (F("0.1445722"), F("0.1445724"))
pb = (F("0.1382975"), F("0.1382976"))
enclosed(a, ma, pa)
enclosed(b, mb, pb)
hlo = F("0.005306")
assert pa[0] - (1+delta)*pb[1] > hlo
assert pa[1] - (1-delta**2)*pb[0] < F("0.006282") < (15*hlo)**2


def hermites(x):
    h = [F(1), x]
    for j in range(1, 31):
        h.append(x*h[-1] - j*h[-2])
    return h


ha, hb = hermites(a), hermites(b)
groups = [(1, 1, "0.980"), (2, 2, "0.096"), (3, 3, "0.980"),
          (4, 12, "0.820"), (13, 24, "0.680"), (25, 32, "0.590")]
checked = []
for lo, hi, cap in groups:
    for n in range(lo, hi+1):
        corners = [m*ha[n-1] - (1+delta)*l*hb[n-1] for m in ma for l in mb]
        assert max(v*v for v in corners) < factorial(n)*(F(cap)*hlo)**2
        checked.append(n)
    print(f"{lo} <= n <= {hi}: |h_n|/h_0 < {cap}")
assert checked == list(range(1, 33))
assert max(r2_upper(32), r2_upper(33)) < F("0.38")**2
assert 33*F("0.18")**2 > 1
tail = F("0.4")*F("0.38")*((b-a)+delta*F("0.18"))/hlo
assert tail < F("0.84")
report("n >= 33 strict ratio upper bound", tail)
assert F("0.99") + 2*F("0.004") < 1
assert 4*16**2 == 1024
print("All exact scalar checks passed.")

