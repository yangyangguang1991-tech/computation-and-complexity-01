"""Exact rational checks for the three tangents in the bright-state calculation.

Run with Python 3.8+ and no third-party packages. Output is JSON on stdout.
All displayed fractions and decimal endpoints are exact.
"""

from fractions import Fraction as Q
import json


TERMS = 60
K_MIN = 1000
A = Q(6)
B = Q(44, 25)
P = Q(21, 500)
R = Q(7, 50)
RATE = Q(913, 1000)
SCALE = 10**12


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def log_interval(x):
    """Enclose log(x) by the odd power series in (x-1)/(x+1)."""
    require(x > 0, "positive logarithm argument")
    v = (x - 1) / (x + 1)
    vv = v * v
    power = v
    total = Q(0)
    for r in range(TERMS):
        total += power / (2 * r + 1)
        power *= vv
    error = 2 * abs(power) / ((2 * TERMS + 1) * (1 - vv))
    return 2 * total - error, 2 * total + error


def outward(x, upper):
    """Round toward +infinity (upper) or -infinity on a decimal grid."""
    n = -((-x * SCALE) // 1) if upper else (x * SCALE) // 1
    sign = "-" if n < 0 else ""
    units, frac = divmod(abs(n), SCALE)
    return f"{sign}{units}.{frac:012d}"


def verify():
    degree_ratio = P + R
    mean_sum = P * A + R * B
    require(degree_ratio == Q(91, 500), "degree ratio")
    require(2 * degree_ratio < 1, "pairwise disjoint occupation pairs")
    require((500 * P).denominator == (500 * R).denominator == 1,
            "integral multiplicities for multiples of 500")
    require(mean_sum == Q(623, 1250), "first symmetric coefficient")
    factor = 2 * mean_sum * (1 + Q(2, K_MIN))
    require(factor < 1, "all nonconstant shift coefficients bounded")
    right = Q(4, 5)
    require(A > B > 0 and B * right**2 > 1, "ordered roots below 4/5")
    checks = []
    for i, (point, ceiling, low, high) in enumerate((
        ("0.3156", "-0.91490", "0", "0.00080"),
        ("0.5071", "-0.91326", "0", "0.00052"),
        ("1.1138", "-0.91618", "-0.00028", "0"),
    )):
        t, ceiling, low, high = map(Q, (point, ceiling, low, high))
        g, h = 1 - A * t**2, 1 - B * t**2
        require(t > 0 and g * h != 0, "interior point")
        require((g < 0) + (h < 0) == i, "correct interval")
        logs = [log_interval(x) for x in (t, abs(g), abs(h))]
        f_min, f_max = [
            1 - 2*t + logs[0][j] + 2*P*logs[1][j] + 2*R*logs[2][j]
            for j in (0, 1)
        ]
        slope = 1/t - 2 - 4*P*A*t/g - 4*R*B*t/h
        require(f_min <= f_max < ceiling, "function upper bound")
        require(low < slope < high, "rational derivative enclosure")
        if i < 2:
            require(t < right and low == 0, "positive tangent slope")
            tangent_upper = ceiling + high * (right - t)
        else:
            require(high == 0, "negative tangent slope")
            tangent_upper = ceiling - low * t
        require(tangent_upper < -RATE, "claimed global exponent")
        checks.append({
            "interval": i + 1,
            "t": point,
            "f_enclosure": [outward(f_min, False), outward(f_max, True)],
            "slope_exact": str(slope),
            "slope_enclosure": [str(low), str(high)],
            "tangent_upper_exact": str(tangent_upper),
            "tangent_upper_decimal": outward(tangent_upper, True),
        })
    return {
        "status": "pass",
        "arithmetic": "exact rational",
        "rate": str(RATE),
        "k_min": K_MIN,
        "k_multiple": 500,
        "max_shift_factor": str(factor),
        "log_series_terms": TERMS,
        "checks": checks,
    }


if __name__ == "__main__":
    print(json.dumps(verify(), sort_keys=True, indent=2))
