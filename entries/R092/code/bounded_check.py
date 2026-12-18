"""Exact finite regression checks for the branch reduction in note 71.

Run python bounded_check.py with a standard Python 3 installation.  The JSON is
written beside this file.  No external data, solver, or floating point is used.

These examples test the algebra, not decidability on arbitrary inputs.  For
each node the script eliminates dependent nonnegative columns with rational
Gaussian elimination.  It deletes a redundant output entry per input pair
because total real mass at the child is fixed by the sender kernel.  The
sparse case keeps the complete ideal support instead.  The independent final
comparison recomputes *all* output entries and variations.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
import json


BITS = (0, 1)
PAIRS = list(product(BITS, repeat=2))
ZERO = F(0)


def check(condition, description):
    if not condition:
        raise AssertionError(description)


def prob(weights):
    total = sum(weights, ZERO)
    check(total > 0, "positive normalizer")
    return [F(w, total) for w in weights]


def tv(p, q):
    return sum((abs(p.get(z, ZERO) - q.get(z, ZERO))
                for z in p.keys() | q.keys()), ZERO) / 2


def conic_reduce(columns, bound):
    """Find lambda >= 0 with A lambda = A 1 by eliminating dependencies."""
    keys = list(columns)
    basis = {}
    coeff = {w: F(1) for w in keys}
    for j, w in enumerate(keys):
        v = list(columns[w])
        c = {w: F(1)}
        for pivot in sorted(basis):
            factor = v[pivot]
            if factor:
                vec, cert = basis[pivot]
                v = [a - factor * b for a, b in zip(v, vec)]
                for i, t in cert.items():
                    c[i] = c.get(i, ZERO) - factor * t
        pivot = next((i for i, t in enumerate(v) if t), None)
        if pivot is not None:
            scale = v[pivot]
            basis[pivot] = ([a / scale for a in v],
                            {i: t / scale for i, t in c.items() if t})
        else:
            check(any(t > 0 for t in c.values()), "dependence sign")
            step = min(coeff[i] / t for i, t in c.items() if t > 0)
            for i, t in c.items():
                coeff[i] -= step * t
            # Old pivot columns may now be gone. Rebuild before eliminating
            # later columns, scaling the survivors by their current weights.
            new = {i: tuple(coeff[i] * x for x in columns[i])
                   for i in keys if coeff[i] > 0}
            check(len(new) < len(columns), "strict elimination")
            tail = (conic_reduce(new, bound) if len(new) > bound
                    else {i: F(1) for i in new})
            answer = {i: t * coeff[i] for i, t in tail.items()}
            check(all(t > 0 for t in answer.values()), "positive retained factors")
            for row in range(len(v)):
                check(sum(t * columns[i][row] for i, t in answer.items()) ==
                      sum(col[row] for col in columns.values()), "conic certificate")
            return answer
    check(len(columns) <= bound, "rank cannot exceed row bound")
    return coeff


class TwoMessages:
    """Two input signs, two local outputs, messages from Alice then Bob."""

    def __init__(self, seed, common, sparse=False):
        rng = Random(seed)
        self.common = common
        self.sparse = sparse
        self.outputs = [(0, 0), (1, 1)] if common or sparse else PAIRS
        self.kept = self.outputs if sparse else self.outputs[:-1]
        self.bound = 2 + 8 + 4 * (len(self.kept) + 2)
        self.width = self.bound + 5
        self.children = {(): list(range(self.width))}
        for w in range(self.width):
            self.children[w,] = list(range(self.width + 1 if w == 0 else 3))
        self.K = {}
        self.local = {}
        self.sim = {}
        self.f = {}
        for h, children in self.children.items():
            for s in BITS:
                weights = [rng.randint(1, 9) for w in children]
                if not h:
                    weights[1] = 0  # only the ideal simulator reaches child 1
                self.K[h, s] = dict(zip(children, prob(weights)))
        for x, y in PAIRS:
            weights = [rng.randint(1, 6) for ij in self.outputs]
            law = dict(zip(self.outputs, prob(weights)))
            self.f[x, y] = {ij: law.get(ij, ZERO) for ij in PAIRS}
        leaves = self.leaves()
        for t in leaves:
            label = rng.randrange(2)
            for party, s in PAIRS:
                r = F(label) if common else F(rng.randrange(9), 8)
                self.local[t, party, s] = (1 - r, r)
        for party, s, u in product(BITS, repeat=3):
            keys = [(t, i) for t in leaves for i in BITS]
            weights = [rng.randint(0, 11) for z in keys]
            # Preserve a descendant of width > bound, and a simulator-only
            # subtree. Both are forced by distinct simulator normalization rows.
            if party == 0 and s == 0:
                weights = [w if t[0] == u else 0
                           for w, (t, _) in zip(weights, keys)]
            self.sim[party, s, u] = dict(zip(keys, prob(weights)))

    def leaves(self):
        return [(w, z) for w in self.children[()] for z in self.children[w,]]

    def real(self, t, x, y, i, j):
        a, b = t
        return (self.K[(), x][a] * self.K[(a,), y][b] *
                self.local[t, 0, x][i] * self.local[t, 1, y][j])

    def ideal(self, party, t, x, y, i, j):
        f = self.f[x, y]
        if party == 0:
            return sum(f[u, j] * self.sim[0, x, u][t, i] for u in BITS)
        return sum(f[i, v] * self.sim[1, y, v][t, j] for v in BITS)

    def statistics(self):
        """Direct enumeration, independent of the compression vectors."""
        ts = self.leaves()
        for h, children in self.children.items():
            if h and h[0] not in self.children[()]:
                continue
            for s in BITS:
                row = [self.K[h, s][w] for w in children]
                check(sum(row) == 1 and min(row) >= 0, "sender row stochastic")
        for sim in self.sim.values():
            row = [sim[t, i] for t in ts for i in BITS]
            check(min(row) >= 0 and sum(row) == 1, "simulator root stochastic")
        out = []
        for x, y in PAIRS:
            P = {(t, i, j): self.real(t, x, y, i, j)
                 for t in ts for i, j in PAIRS}
            M = {(i, j): sum(P[t, i, j] for t in ts) for i, j in PAIRS}
            check(sum(M.values()) == 1, "actual joint law")
            dist = [tv(M, self.f[x, y])]
            for party in BITS:
                Q = {(t, i, j): self.ideal(party, t, x, y, i, j)
                     for t in ts for i, j in PAIRS}
                check(sum(Q.values()) == 1, "projected ideal joint law")
                dist.append(tv(P, Q))
            out.append((tuple(M.values()), tuple(dist)))
        return out

    def column(self, h, w):
        prefix = h + (w,)
        ts = [t for t in self.leaves() if t[:len(prefix)] == prefix]
        col = [self.K[h, s][w] for s in BITS]
        col += [sum(sim[t, i] for t in ts for i in BITS)
                for sim in self.sim.values()]
        for x, y in PAIRS:
            col += [sum(self.real(t, x, y, i, j) for t in ts)
                    for i, j in self.kept]
            for side in BITS:
                col.append(sum(abs(self.real(t, x, y, i, j) -
                                   self.ideal(side, t, x, y, i, j))
                               for i, j in PAIRS for t in ts))
        check(len(col) == self.bound, "dimension including all simulator indices")
        return tuple(col)

    def reduce_node(self, h):
        children = self.children[h]
        columns = {w: self.column(h, w) for w in children}
        factors = conic_reduce(columns, self.bound)
        check(0 < len(factors) <= self.bound < len(children), "finite support")
        original = self.statistics()
        current = self.leaves()
        # Negative control. A kept subset without the common simulator scaling
        # loses mass, even though the real sender can still be normalized.
        retained = [t for t in current if t[:len(h)] != h or t[len(h)] in factors]
        check(any(sum(sim[t, i] for t in retained for i in BITS) != 1
                  for sim in self.sim.values()), "omitted scaling detected")
        for w, factor in factors.items():
            for s in BITS:
                self.K[h, s][w] *= factor
            for t in current:
                if t[:len(h)+1] == h + (w,):
                    for sim in self.sim.values():
                        for i in BITS:
                            sim[t, i] *= factor
        self.children[h] = list(factors)
        self.compare(original, self.statistics())
        return {"prefix": list(h), "old_width": len(children),
                "new_width": len(factors),
                "nonunit_factors": sum(t != 1 for t in factors.values()),
                "omitted_simulator_scaling_detected": True}

    def compare(self, old, new):
        for (m, ds), (n, es) in zip(old, new):
            check(ds == es, "all three TV rows per input")
            if self.sparse:
                check(m[0] == n[0] and m[3] == n[3], "ideal-support output entries")
            else:
                check(m == n, "complete real output law")

    def run(self):
        old = self.statistics()
        before = len(self.leaves())
        steps = [self.reduce_node(()), self.reduce_node((0,))]
        check(1 in self.children[()] and all(self.K[(), s][1] == 0 for s in BITS),
              "simulator-only branch retained")
        new = self.statistics()
        self.compare(old, new)
        if self.sparse:
            check(old != new, "off-support real masses may change separately")
        return {"common_output": self.common, "diagonal_target_only": self.sparse,
                "reduced_bound": self.bound,
                "leaves_before": before, "leaves_after": len(self.leaves()),
                "simulator_only_branch": True, "reductions": steps,
                "tv_none_A_B_by_input_00_01_10_11":
                    [[str(d) for d in distances] for _, distances in new],
                "all_tv_rows_equal": True,
                "target_support_probabilities_equal": True,
                "entire_actual_output_tables_equal": old == new}


def check_full_views():
    """Enumerate reused private tapes and lift two deliberately imperfect simulators."""
    tapes = list(range(8))
    weights = [prob([1, 2, 3, 4, 1, 3, 4, 2]), prob([4, 3, 2, 1, 3, 1, 2, 4])]

    def alice(x, a):
        return x ^ (a & 1)

    def bob(y, m, b):
        return y ^ m ^ (b & 1)

    def out(s, t, coin):
        return s ^ t[0] ^ t[1] ^ ((coin >> 1) & 1)

    result = []
    for side in BITS:
        for x, y in PAIRS:
            full = defaultdict(F)
            projected = defaultdict(F)
            for a, b in product(tapes, repeat=2):
                m = alice(x, a)
                t = (m, bob(y, m, b))
                i, j = out(x, t, a), out(y, t, b)
                mass = weights[0][a] * weights[1][b]
                full[t, i, j, (a, b)[side]] += mass
                projected[t, i, j] += mass
            # A symmetric ideal bit, sampled once and kept as the honest output.
            ideal = defaultdict(F)
            for u in BITS:
                honest_mass = (F(2, 3) if u == (x ^ y) else F(1, 3))
                for t in PAIRS:
                    for own in BITS:
                        mass = honest_mass * (F(3, 4) if own == u else F(1, 4)) / 4
                        i, j = (own, u) if side == 0 else (u, own)
                        ideal[t, i, j] += mass

            def lift(record):
                expanded = {}
                s = (x, y)[side]
                for (t, i, j), mass in record.items():
                    own = (i, j)[side]
                    # The condition uses exactly the local known input, record,
                    # local output and candidate tape. No other input is used.
                    allowed = [c for c in tapes if out(s, t, c) == own and
                               (alice(s, c) == t[0] if side == 0
                                else bob(s, t[0], c) == t[1])]
                    check(len(allowed) == 2, "nontrivial hidden tape reconstruction")
                    posterior = prob([weights[side][c] for c in allowed])
                    for c, p in zip(allowed, posterior):
                        expanded[t, i, j, c] = p * mass
                return expanded

            check(lift(projected) == full, "reconstruct the exact private view")
            check(tv(full, lift(ideal)) == tv(projected, ideal),
                  "shared reconstruction does not increase TV")
            result.append(str(tv(projected, ideal)))
    return result


def boundary_checks():
    """Exact arithmetic in Q(sqrt(2)) using pairs for a+b*sqrt(2)."""
    def add(x, y):
        return x[0] + y[0], x[1] + y[1]

    def mul(x, y):
        return x[0]*y[0] + 2*x[1]*y[1], x[0]*y[1] + x[1]*y[0]

    t = (ZERO, F(1, 2))
    s = (F(1), F(-1, 2))
    check(mul(t, t) == (F(1, 2), ZERO), "positive bit diagonal atom is 1/2")
    check(mul(s, s) == (F(3, 2), F(-1)), "other diagonal atom")
    check(add(mul(t, s), mul(t, s)) == (F(-1), F(1)), "TV = sqrt(2)-1")
    check(tv({(0, 0): F(1)}, {(0, 0): F(1, 2), (1, 1): F(1, 2)}) == F(1, 2),
          "no messages and exact agreement imply a deterministic bit")
    # Independent fair labels with the simulator swapping both labels have
    # zero transcript-only error but unit joint error against the honest label.
    real = {(0, 0): F(1, 2), (1, 1): F(1, 2)}
    wrong = {(0, 1): F(1, 2), (1, 0): F(1, 2)}
    check(tv(real, wrong) == 1, "joint mismatch")
    def marginal(row):
        return {t: sum(row.get((t, z), ZERO) for z in BITS) for t in BITS}
    check(tv(marginal(real), marginal(wrong)) == 0, "dropping honest output detected")
    return {"zero_message_independent_bits_tv": "sqrt(2)-1",
            "zero_message_always_equal_tv": "1/2",
            "fixed_swapped_simulator_joint_tv": 1,
            "fixed_swapped_simulator_transcript_tv": 0}


def main():
    data = {"arithmetic": "fractions.Fraction and Q(sqrt(2))",
            "seeds": [7101, 7102, 7103],
            "compression": [TwoMessages(7101, False).run(), TwoMessages(7102, True).run(),
                            TwoMessages(7103, False, sparse=True).run()],
            "projected_and_lifted_tv_A_then_B": check_full_views(),
            "boundary": boundary_checks(), "passed": True}
    payload = json.dumps(data, indent=2, ensure_ascii=False) + "\n"
    Path(__file__).with_suffix(".json").write_text(payload, encoding="utf-8")
    print(payload, end="")


if __name__ == "__main__":
    main()
