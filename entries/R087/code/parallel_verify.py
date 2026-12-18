"""Exact regression checks for the parallel-completion proof, parallel.

Run python -B -I parallel_verify.py (writes parallel_verify.json next to this file).
Extra rectangles may be appended with
  --rectangle=-1/4,1/3,-2/3,1/7,0,-1/5
where the six fields are x-,x+,y-,y+,x0,y0. Decimal strings are exact.

The two scalar directions are checked on every old vertex, including
negative new factors. Coefficients from closed formulas are compared with
explicit phase walks and the deadline distributions from a splitting tree.
The tensor examples compute probabilities on actual two-bit strings and
re-expand them in affine product bases, including a signed expansion.
They check the minimum taken on individual vertices before extension.
These finite checks are diagnostics, not a formal proof for all parameters.
All non-integral arithmetic uses fractions.Fraction. No optimization solver
or source from the original calculations is imported.
"""
import argparse
import json
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod
from pathlib import Path


SIGNS = (-1, 1)
PAIR = tuple(product(SIGNS, repeat=2))
MASK = tuple(product((0, 1), repeat=2))
checks = Counter()


def check(kind, condition, witness=()):
    if not condition:
        raise ArithmeticError((kind, witness))
    checks[kind] += 1


def rectangle(row):
    l, r, b, t, x, y = map(F, row.split(","))
    if not (-1 < l < 0 < r < 1 and -1 < b < 0 < t < 1
            and l < x < r and b < y < t):
        raise ValueError("Require inner knots of opposite signs and interior means")
    return l, r, b, t, x, y


class R:
    def __init__(self, row):
        l, r, b, t, self.x0, self.y0 = row
        self.x = {-1: l, 1: r}
        self.y = {-1: b, 1: t}
        self.u = {e: (1-e*self.x[e])/(1-e*self.x[-e]) for e in SIGNS}
        self.v = {e: (1-e*self.y[e])/(1-e*self.y[-e]) for e in SIGNS}

    def hx(self, t, x):
        return (1-t*x)/(1-t*self.x[-t])

    def hy(self, s, y):
        return (1+s*y)/(1+s*self.y[s])

    def px(self, s, x):
        return (x-self.x[-s])/(self.x[s]-self.x[-s])

    def py(self, t, y):
        return (y-self.y[-t])/(self.y[t]-self.y[-t])

    def U(self, j, e):
        return (self.u[e]*self.u[-e])**(j//2) * self.u[e]**(j % 2)

    def V(self, j, e):
        return (self.v[e]*self.v[-e])**(j//2) * self.v[e]**(j % 2)

    @lru_cache(maxsize=4096)
    def C(self, d, n, s, t):
        if n < 1:
            raise ValueError("C is defined for positive n")
        high, low = n//2, (n-1)//2
        if d == "A":
            return self.V(high, s)*self.U(low, -t)
        return self.U(high, -t)*self.V(low, s)

    def G(self, n, e):
        return self.U((n+1)//2, e)*self.V(n//2, e)

    def local(self, d, n, s, t, x, y):
        return 1-self.C(d, n, s, t)*self.hx(t, x)*self.hy(s, y)


def terminal_tests(r):
    targets = [(e, r.y[e]) for e in SIGNS]+[(r.x[e], -e) for e in SIGNS]
    for s, t in PAIR:
        check("pure_X_coefficient_scale",
              all(1-r.hx(t, x) == (1-r.u[t])*r.px(t, x)
                  for x in (-1, 1, r.x0)))
        for x, y in targets:
            a, b = r.hx(t, x), r.hy(s, y)
            for raw_x in (a, 1-a):
                check("X_separator_zeros", max(0, -raw_x)*abs(r.py(t, y)) == 0)
            for raw_y in (b, 1-b):
                check("Y_separator_zeros", max(0, -raw_y)*abs(r.px(s, x)) == 0)
            if 0 <= a <= 1 and 0 <= b <= 1:
                check("unit_on_compatible_terminal", a*b == 0, (s, t, x, y))
        for x, y in product((t, r.x[-t]), (-s, r.y[s])):
            check("old_basis_zero_or_one",
                  r.hx(t, x) == int(x != t) and r.hy(s, y) == int(y != -s))
            check("one_message_nonnegative", 0 <= r.local("A", 1, s, t, x, y) <= 1)


def scalar_tests(r, depth):
    for s, t in PAIR:
        a = b = F(1)
        for n in range(1, depth+1):
            ca = r.C("A", n, s, t)
            cb = r.C("B", n, s, t)
            check("closed_vs_phase_A", ca == a and 0 < ca <= 1)
            check("closed_vs_phase_B", cb == b and 0 < cb <= 1)
            a *= (r.v[s], r.u[-t], r.v[-s], r.u[t])[(n-1) % 4]
            b *= (r.u[-t], r.v[s], r.u[t], r.v[-s])[(n-1) % 4]
            initial = ca*r.hx(t, r.x[s])
            check("initial_X_lower_bound", initial >= r.G(n, s))
            if t == s:
                check("initial_X_identity", initial == r.G(n, s))
            else:
                last = s*(-1)**((n-1)//2)
                check("missing_last_X_index", initial*r.u[last] == r.G(n, s))
            for y in (-s, r.y[s]):
                actual = r.local("A", n, s, t, r.x[s], y)
                check("initial_vertex_bound", 0 <= actual <= 1-r.G(n, s)*r.hy(s, y))
            if n == 1:
                continue
            check("A_flip", ca == r.v[s]*r.C("B", n-1, -s, t))
            check("B_flip", cb == r.u[-t]*r.C("A", n-1, s, -t))
            check("A_stay", ca <= r.C("B", n-1, s, t))
            check("B_stay", cb <= r.C("A", n-1, s, t))
            for x, y, j in product((t, r.x[-t]), (-s, r.y[s]), SIGNS):
                next_b = r.local("B", n-1, j, t, x, y)
                next_a = r.local("A", n-1, s, j, x, y)
                checks["negative_B_factors"] += int(next_b < 0)
                checks["negative_A_factors"] += int(next_a < 0)
                check("A_to_B_absolute_vertex", abs(next_b) <= r.local("A", n, s, t, x, y),
                      (n, x, y, s, t, j))
                check("B_to_A_absolute_vertex", abs(next_a) <= r.local("B", n, s, t, x, y),
                      (n, x, y, s, t, j))


def tree_tests(row, depth):
    """Generate both initial directions directly. Use signed affine rotation
    (x,y) -> (y,-x) only for the closed Bob-first formula, not the tree."""
    l, r, b, t, x, y = row
    period = ((1-r)*(1+l)*(1-t)*(1+b))/((1-l)*(1+r)*(1-b)*(1+t))
    corners = [(r, t), (l, t), (l, b), (r, b)]
    targets = [(1, t), (l, 1), (-1, b), (r, -1)]
    for d, rotated in (("A", row), ("B", (b, t, -r, -l, y, -x))):
        f = R(rotated)
        if d == "A":
            mass = [(x-l)/(r-l)*(y+1)/(t+1), 0,
                    (r-x)/(r-l)*(1-y)/(1-b), 0]
        else:
            mass = [0, (y-b)/(t-b)*(1-x)/(1-l), 0,
                    (t-y)/(t-b)*(1+x)/(1+r)]
        survival = []
        for n in range(depth+1):
            loss = sum(mass)
            pred = sum(f.px(e, f.x0)*f.G(n, e)*f.hy(e, f.y0) for e in SIGNS)
            check("tree_start_"+d, 0 <= loss <= 1 and pred == loss, (d, n, row, loss, pred))
            survival.append(loss)
            if n >= 4:
                check("period_"+d, survival[n] == period*survival[n-4])
            new = [F(0)]*4
            for i, prob in enumerate(mass):
                j = (i+1) % 4
                axis = i % 2
                z, w, a = corners[i][axis], corners[j][axis], targets[i][axis]
                split = F(a-z)/(a-w)
                check("corner_barycenter", all((1-split)*targets[i][h]+split*corners[j][h]
                                              == corners[i][h] for h in (0, 1)))
                new[j] = prob*split
            mass = new


def vertex(means):
    return {bits: prod(F(1+b*m)/2 for b, m in zip(bits, means)) for bits in PAIR}


def mix(weights, laws):
    return {bits: sum(w*laws[j][bits] for j, w in weights.items()) for bits in PAIR}


def mean(law, fn):
    return sum(p*fn(bits) for bits, p in law.items())


def hull(law, rs, s, side):
    def weight(bits, mask):
        factors = []
        for r, e, b, m in zip(rs, s, bits, mask):
            h = r.hx(e, b) if side == "X" else r.hy(e, b)
            factors.append(h if m else 1-h)
        return prod(factors)
    coeff = {m: mean(law, lambda bits: weight(bits, m)) for m in MASK}
    verts = {m: vertex([(r.x[-e] if i else e) if side == "X" else
                        (r.y[e] if i else -e) for r, e, i in zip(rs, s, m)]) for m in MASK}
    check("two_bit_hull_reconstruction", all(v >= 0 for v in coeff.values())
          and sum(coeff.values()) == 1 and mix(coeff, verts) == law)
    return coeff, verts


def tensor_example(rs, pw, qlaw, t, depth, tag):
    """W is a vertex of just the X simplex. All F evaluations below use
    actual posterior probabilities on the sixteen possible input pairs."""
    inner = {e: vertex([r.x[i] for r, i in zip(rs, e)]) for e in PAIR}
    plaw = mix(pw, inner)
    qt = mean(qlaw, lambda b: prod(r.py(i, z) for r, i, z in zip(rs, t, b)))
    check("supported_t", qt != 0)
    for law in (plaw, qlaw):
        check("two_bit_correlated", law[1, 1]*law[-1, -1] != law[1, -1]*law[-1, 1])
    for e in pw:
        hull(qlaw, rs, e, "Y")
    pcoord, W = hull(plaw, rs, t, "X")
    icoord = {e: hull(inner[e], rs, t, "X")[0] for e in pw}

    def value(d, n, P, s):
        return sum(P[x]*qlaw[y]*prod(r.local(d, n, a, b, c, z)
                   for r, a, b, c, z in zip(rs, s, t, x, y))
                   for x, y in product(PAIR, repeat=2))

    sample = None
    strict = 0
    for n in range(1, depth+1):
        rows = {m: {e: value("A", n, W[m], e) for e in pw} for m in MASK}
        L = {m: min(row.values()) for m, row in rows.items()}
        check("vertex_envelope_nonnegative", min(L.values()) >= 0)
        if n >= 2:
            for m, sp in product(MASK, PAIR):
                check("next_below_vertex_envelope", abs(value("B", n-1, W[m], sp)) <= L[m])
        ext = sum(pcoord[m]*L[m] for m in MASK)
        min_after = min(value("A", n, plaw, e) for e in pw)
        diag = sum(pw[e]*value("A", n, inner[e], e) for e in pw)
        final = sum(pw[e]*mean(qlaw, lambda y: prod(
            1-r.G(n, i)*r.hy(i, j) for r, i, j in zip(rs, e, y))) for e in pw)
        recomposed = sum(pw[e]*sum(icoord[e][m]*L[m] for m in MASK) for e in pw)
        check("affine_vertex_minimum", ext == recomposed and ext <= min_after)
        check("envelope_then_diagonal", 0 <= ext <= diag <= final <= 1)
        if ext < min_after:
            strict += 1
            if sample is None:
                sample = dict(n=n, vertex_min_then_mix=str(ext), mix_then_min=str(min_after),
                              diagonal=str(diag), final_bound=str(final),
                              vertex_values={str(m): str(v) for m, v in L.items()})
    return dict(example=tag, q_t=str(qt), strict_envelopes=strict, first_strict=sample)


def negative_controls():
    """Mutations must be rejected by the corresponding exact inequality."""
    r = R(rectangle("-1/5,2/3,-1/4,3/7,0,0"))
    s, t = 1, 1
    x, y = r.x[-t], r.y[s]
    # Mutant 1 replaces -t by t in C^B_2 at a flipped Alice step n=3.
    wrong = 1-r.u[t]*r.hx(t, x)*r.hy(-s, y)
    old = r.local("A", 3, s, t, x, y)
    check("negative_control_rejected", abs(wrong) > old, (wrong, old))
    # Mutant 2 flips the knot sign in the terminal X separator's Y factor.
    x, y = -t, r.y[-t]
    bad = max(0, r.hx(t, x)-1)*abs(r.py(-t, y))
    check("negative_control_rejected", bad > 0)
    return dict(wrong_B_index=dict(abs_new=str(abs(wrong)), old=str(old)),
                wrong_Y_separator=dict(terminal_value=str(bad)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rectangle", type=rectangle, action="append", default=[])
    parser.add_argument("--depth", type=int, default=17)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_suffix(".json"))
    args = parser.parse_args()
    if args.depth < 5:
        parser.error("depth must be at least 5")
    grid = (F(1, 7), F(1, 2), F(4, 5))
    rows = [(-l, r, -b, t, (2*r-l)/3, (t-3*b)/4)
            for l, r, b, t in product(grid, repeat=4)]
    rows += [rectangle("-1/999,997/998,-1/257,113/115,1/12,0"),
             rectangle("-99/101,1/191,-999/1000,1/699,0,-1/2"),
             rectangle("-1/10000,1/10000,-1/10000,1/10000,0,0")]
    rows.extend(args.rectangle)
    for row in rows:
        r = R(row)
        terminal_tests(r)
        scalar_tests(r, args.depth)
        tree_tests(row, args.depth)
    weights = {(1, 1): F(2, 5), (-1, -1): F(3, 5)}
    rs = [R(rectangle("-1/3,1/2,-1/4,2/5,0,0")),
          R(rectangle("-3/8,1/4,-1/2,1/3,0,0"))]
    qinner = {e: vertex([r.y[i] for r, i in zip(rs, e)]) for e in PAIR}
    Q = mix({(1, -1): F(3, 4), (-1, 1): F(1, 4)}, qinner)
    demo1 = tensor_example(rs, weights, Q, (1, -1), args.depth, "unequal_knots")
    check("strict_envelope_present", demo1["strict_envelopes"] > 0)
    rs = [R(rectangle("-1/3,1/3,-1/3,1/3,0,0")) for _ in range(2)]
    Q = {(a, b): (1+F(a*b, 5))/4 for a, b in PAIR}
    demo2 = tensor_example(rs, weights, Q, (1, -1), args.depth, "negative_inner_coefficient")
    check("negative_q_used", F(demo2["q_t"]) < 0)
    failures = negative_controls()
    report = dict(arithmetic="fractions.Fraction", rectangles=len(rows),
                  extra_rectangles=[[str(x) for x in row] for row in args.rectangle],
                  maximum_n=args.depth, maximum_tree_deadline=args.depth+2,
                  counts=dict(sorted(checks.items())), tensor_examples=[demo1, demo2],
                  deliberately_invalid_and_rejected=failures, passed=True)
    text = json.dumps(report, indent=2, sort_keys=True)+"\n"
    args.output.write_text(text, encoding="utf-8")
    print(text, end="")


if __name__ == "__main__":
    main()
