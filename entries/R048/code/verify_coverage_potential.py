"""Independent finite checks for the ternary Pauli covering construction.

Run with standard Python 3.9+ and no optimization flags. No main algorithm,
linear algebra library, floating point arithmetic, random sampling or files
are needed. The exhaustive tree and the dual formula are only test oracles.
"""

from collections import Counter
from itertools import combinations, product
from math import comb


def audit(n, m, totals):
    # Dimensions m x n, including empty matrices. We test all 0 <= t <= n
    # for the identities and all 0 <= w <= min(n,m) for derandomization.
    G = [[None] * n for _ in range(m)]
    axes = range(n)
    levels = range(n + 1)
    targets = range(min(m, n) + 1)
    count = [comb(n, t) for t in levels]
    supports = [list(combinations(axes, t)) for t in levels]
    z_words = list(product(range(3), repeat=m))
    # Fix entries in a diagonal order, testing partially filled rows and
    # columns simultaneously. A prefix means the first d positions here.
    order = sorted(product(range(m), axes), key=lambda ij: (sum(ij), ij[1]))
    dual = []
    for c in product(range(3), repeat=n):
        pos = [(j, v) for j, v in enumerate(c) if v]
        if pos and pos[0][1] == 1:
            dual.append(pos)
    assert 2 * len(dual) == 3**n - 1

    def dual_sum(free):
        # Sum C(n,t) P_t over ALL completions. For a projective vector c
        # a row constraint G_i c=0 with any relevant free entry divides
        # the completion count by 3. A fully fixed row may rule c out.
        mass = [0] * (n + 1)
        for pos in dual:
            mult = 3**free
            for row in G:
                if any(row[j] is None for j, v in pos):
                    mult //= 3
                elif sum(row[j] * v for j, v in pos) % 3:
                    mult = 0
                    break
            mass[len(pos)] += mult
        return [sum(mass[k] * comb(n - k, t - k) for k in range(1, t + 1))
                for t in levels]

    def leaf():
        # Retain multiplicities in the h_z sum, discard them for coverage.
        cols = list(zip(*G)) if m else [()] * n
        words = [tuple(sum(a * b for a, b in zip(z, col)) % 3
                       for col in cols) for z in z_words]
        hist = Counter(word.count(0) for word in words)
        unique = set(words)
        totals["matrices"] += 1
        totals["repeated_settings"] += len(unique) < len(words)
        val, missing, bad = [], [], []
        for t in levels:
            # Each S contributes the number (3^d - 1)/2 of projective
            # dependencies where d is its codimension in F_3^t.
            p = holes = deficient = 0
            for S in supports[t]:
                image = {tuple(a[j] for j in S) for a in unique}
                size = len(image)
                ratio, rem = divmod(3**t, size)
                assert not rem and ratio in (3**i for i in range(t + 1))
                p += (ratio - 1) // 2
                holes += 3**t - size
                deficient += size < 3**t
            moment = sum(f * comb(h, t) for h, f in hist.items())
            assert 3**t * moment == 3**m * (count[t] + 2 * p)
            assert deficient <= p and 3 * holes <= 2 * 3**t * p
            val.append(p)
            missing.append(holes)
            bad.append(deficient)
            totals["support_images"] += count[t]
            totals["strict_bad_bound_shells"] += deficient < p
            if t:
                assert bad[t-1] * count[t] <= bad[t] * count[t-1]
                assert 3 * missing[t-1] * count[t] <= missing[t] * count[t-1]
                assert t * val[t-1] * count[t] <= (t-1) * p * count[t-1]
        assert val[0] == missing[0] == bad[0] == 0
        # Independent direct Pauli string test for the small instances.
        # Here -1 denotes I, and 0,1,2 denote X,Y,Z.
        if m * n <= 6:
            direct = [0] * (n + 1)
            for a in product(range(-1, 3), repeat=n):
                if not any(all(x < 0 or x == y for x, y in zip(a, word))
                           for word in unique):
                    direct[n - a.count(-1)] += 1
            assert direct == missing
            totals["direct_Paulis"] += 4**n
        return val, [(tuple(missing), tuple(bad), tuple(val))] * len(targets)

    def visit(d):
        # Compute the exact unnormalized conditional mean by averaging
        # over every remaining completion via exhaustive recursion.
        free = len(order) - d
        expected = dual_sum(free)
        if not free:
            observed, picks = leaf()
        else:
            totals["partial_prefixes"] += 1
            i, j = order[d]
            children = []
            for digit in (0, 1, 2):
                G[i][j] = digit
                children.append(visit(d + 1))
            G[i][j] = None
            observed = [sum(a[t] for a, _ in children) for t in levels]
            picks = []
            for w in targets:
                best, chosen = min(children, key=lambda pair: pair[0][w])
                assert 3 * best[w] <= expected[w]
                # The greedy descendant stays below this prefix's mean.
                assert chosen[w][2][w] * 3**free <= expected[w]
                picks.append(chosen[w])
                totals["branch_minima"] += 1
        assert expected == observed, (n, m, d, G, expected, observed)
        return observed, picks

    sums, greedy = visit(0)
    for t in levels:
        assert 2 * 3**m * sums[t] == 3**(m*n) * count[t] * (3**t - 1)
    for w in targets:
        missing, bad, val = greedy[w]
        assert 2 * 3**m * val[w] <= count[w] * (3**w - 1)
        for t in range(w + 1):
            assert 2 * 3**m * bad[t] <= count[t] * (3**w - 1)
            if w:
                assert (3 * w * 3**m * missing[t]
                        <= t * 3**t * count[t] * (3**w - 1))
        assert (3 * 3**m * sum(missing[:w+1])
                <= (3**w - 1) * sum(3**t * count[t] for t in range(w + 1)))
        totals["greedy_targets"] += 1
    totals["dimensions"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Rerun Python without -O so that assertions execute.")
    totals = Counter()
    for n in range(5):
        for m in range(5):
            if m * n <= 9:
                audit(n, m, totals)
    import json
    print(json.dumps(totals, sort_keys=True, indent=2))
