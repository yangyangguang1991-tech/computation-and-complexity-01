"""Certified quantile brackets for a ternary star. Python 3.10+, standard library."""
from functools import lru_cache
from math import comb
from fractions import Fraction
import json

DEN = 1 << 160
M = 10**6
K = 14

def multiply(x, y):
    return x[0]*y[0]//DEN, (x[1]*y[1]+DEN-1)//DEN

@lru_cache(None)
def conditional(h, all_axes):
    # Each private word is ternary. In the full pattern case, all three
    # symbols must occur at least K times in each fixed core class.
    if h < (3 if all_axes else 1)*K:
        return 0, 0
    total = 3**h
    one = sum(comb(h, i)*2**(h-i) for i in range(K))
    good = total - one
    if all_axes:
        two = sum(comb(h, i)*comb(h-i, j) for i in range(K) for j in range(K))
        # h>=3K precludes three simultaneous deficits.
        good = total - 3*one + 3*two
    base = good*DEN//total, (good*DEN+total-1)//total
    out = DEN, DEN
    power = M
    while power:
        if power & 1:
            out = multiply(out, base)
        base = multiply(base, base)
        power >>= 1
    return out

def cdf(n, all_axes):
    lower = upper = 0
    if all_axes:
        for h in range(n+1):
            if h < 3*K:
                continue
            for j in range(3*K, n-h-3*K+1):
                k = n-h-j
                weight = comb(n,h)*comb(n-h,j)
                a, b = multiply(conditional(h, True),
                                multiply(conditional(j, True), conditional(k, True)))
                lower += weight*a
                upper += weight*b
    else:
        for h in range(n+1):
            weight = comb(n,h)*2**(n-h)
            a, b = conditional(h, False)
            lower += weight*a
            upper += weight*b
    denominator = 3**n * DEN
    return Fraction(lower, denominator), Fraction(upper, denominator)

def check():
    report = {}
    for all_axes, quantiles in ((False, [275,318,369]), (True, [333,358,398])):
        for pct, n in zip((5,50,95), quantiles):
            before = cdf(n-1, all_axes)[1]
            after = cdf(n, all_axes)[0]
            if not before < Fraction(pct,100) <= after:
                raise ArithmeticError((all_axes,pct,n))
            report[('nine' if all_axes else 'one')+'_'+str(pct)] = {
                'quantile':n, 'upper_before':str(before), 'lower_at':str(after)}
    return report

if __name__ == '__main__':
    print(json.dumps(check(), indent=2))
