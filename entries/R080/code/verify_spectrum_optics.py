"""Finite exact checks of interpolation and witness identities in dipe_spectrumb*.

Run with Python 3.10+ using only its standard library.
Checks use rational arithmetic and fixed finite ranges. They do not substitute
for the uniform bounds proved in the accompanying articles.
"""
from fractions import Fraction as Q
from math import comb, factorial, prod
from itertools import product


def polynomial_times_linear(poly, intercept, slope):
    out = [Q(0)] * (len(poly) + 1)
    for h, a in enumerate(poly):
        out[h] += intercept * a
        out[h + 1] += slope * a
    return out


def cardinal(grid, i):
    p = [Q(1)]
    for j in grid:
        if j != i:
            p = polynomial_times_linear(p, -j / (i - j), Q(1) / (i - j))
    return p


def grid_checks():
    count = 0
    for r in range(2, 13):
        for grid in (
            [Q(i * i) for i in range(r + 1)] + [Q(i) for i in (2, 3, 5, 6, 7)],
            [Q(i) for i in range(-r, r + 1)] + [Q(1, 2), Q(-1, 2)],
        ):
            polys = [cardinal(grid, i) for i in grid]
            for j in range(min(7, len(grid))):
                for h in range(len(grid)):
                    got = sum(p[j] * i**h for p, i in zip(polys, grid))
                    assert got == int(j == h)
                    count += 1
        for i in range(1, r + 1):
            f = Q(factorial(r) ** 2, factorial(r - i) * factorial(r + i))
            sq = prod(Q(v * v, abs(v * v - i * i)) for v in range(1, r + 1) if v != i)
            signed = prod(Q(abs(v), abs(v - i)) for v in range(-r, r + 1) if v not in (0, i))
            assert sq == 2 * f and signed == f
            count += 2
    return count


def cheb(n):
    # T_n(1-2x) via the three-term recurrence, without the closed formula
    prev, cur = [Q(1)], [Q(1), Q(-2)]
    if n == 0:
        return prev
    for _ in range(1, n):
        nxt = polynomial_times_linear(cur, 2, -4)
        for i in range(len(prev)):
            nxt[i] -= prev[i]
        prev, cur = cur, nxt
    return cur


def bernstein_coefficients(poly, T):
    # x^h has Bernstein coefficients (a)_h / (T)_h at index a.
    return [sum(poly[h] * Q(comb(a, h), comb(T, h))
                for h in range(min(a + 1, len(poly)))) for a in range(T + 1)]


def witness_checks():
    count = 0
    for n in range(2, 17):
        c = cheb(n)
        for h in range(n + 1):
            closed = Q((-4) ** h * prod(n * n - i * i for i in range(h)),
                       factorial(2 * h))
            assert c[h] == closed
            count += 1
        assert sum(abs(a) for a in c) <= 6 ** n
        for T in (2 * n, 3 * n + 1):
            for k in range(1 + min(4, n // 2)):
                p = [Q(0) if h < k else a * Q(T, 16 * n) ** h
                     for h, a in enumerate(c)]
                for _ in range(T - n):
                    p = polynomial_times_linear(p, 1, -1)
                coeffs = bernstein_coefficients(p, T)
                assert max(map(abs, coeffs)) <= 6 ** n
                for j in range(max(1, k), 1 + n // 2):
                    b = Q(factorial(j), factorial(2 * j)) * Q(3, 16) ** j
                    assert abs(p[j]) * factorial(j) >= b * (T * n) ** j
                    count += 1
        for B in (Q(1, 3), Q(1), Q(n), Q(4 * n)):
            diag = [a * factorial(h) / B**h for h, a in enumerate(c)]
            assert max(map(abs, diag)) <= 6 ** n * max(Q(1), Q(n) / B) ** n
            for x in (Q(0), Q(1, 7), B / 2, B, 2 * B):
                # Compare the polynomial response before the common exp(-x).
                lhs = sum(a * x**h / factorial(h) for h, a in enumerate(diag))
                rhs = sum(a * (x / B)**h for h, a in enumerate(c))
                assert lhs == rhs
                count += 1
    return count


def subindices(j):
    return product(*(range(i + 1) for i in j))


def multi_choose(j, h):
    return prod(comb(a, b) for a, b in zip(j, h))


def count_checks():
    count = 0
    for j in ((1,), (3,), (1, 2), (2, 2), (1, 2, 3), (2, 1, 2, 1)):
        for T in (sum(j), sum(j) + 5):
            fall = lambda a: factorial(T) // factorial(T - a)
            for l in subindices(j):
                # Direct expansion of a single multinomial basis element.
                a = Q(fall(sum(l)), prod(factorial(i) for i in l))
                deriv = {}
                for h in subindices(j):
                    deriv[h] = Q(0)
                    if all(b <= c for b, c in zip(l, h)):
                        rem = tuple(x - y for x, y in zip(h, l))
                        b = Q(factorial(T - sum(l)),
                              factorial(T - sum(h)) * prod(factorial(i) for i in rem))
                        deriv[h] = a * b * (-1) ** sum(rem) * prod(factorial(i) for i in h)
                    sign = -1 if (sum(h) - sum(l)) % 2 else 1
                    assert deriv[h] == fall(sum(h)) * sign * multi_choose(h, l)
                    count += 1
                recovered = sum(multi_choose(j, h) * deriv[h] / fall(sum(h))
                                for h in subindices(j))
                assert recovered == int(j == l)
                count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without the -O switch to enable assertions")
    print("Exact interpolation identities", grid_checks())
    print("Exact Chebyshev identities and derivative bounds", witness_checks())
    print("Exact multinomial differentiation and inversion identities", count_checks())
