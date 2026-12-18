"""Independent exact verifier of the four-rotation representatives.

Use phase-free single-site labels 0,1,2,3 for I,X,Z,Y. Keep amplitudes
as integer pairs (a,b) for (a + b sqrt(2)) / sqrt(2)^t after t rotations.
This verifies the finite reduction targets, not the reduction theorem.
"""
import itertools
import json
from pathlib import Path


def image(u, columns):
    result = 0
    for i, c in enumerate(columns):
        if u & (1 << i):
            result ^= c
    return result


def phase(a, b):
    """Return e modulo four with P(a) P(b) = i^e P(a xor b)."""
    power = 0
    while a and b:
        x, y = a & 3, b & 3
        if x and y and x != y:
            power += 1 if (x - y) % 3 == 1 else -1
        a >>= 2
        b >>= 2
    return power % 4


def probabilities(axes, start, size):
    values = {start: (1, 0)}
    for axis in axes:
        nxt = {}

        def add(u, x, y):
            a, b = nxt.get(u, (0, 0))
            nxt[u] = a + x, b + y

        for u, (a, b) in values.items():
            p = phase(abs(axis), u)
            if p % 2:
                sign = (-1 if p == 1 else 1) * (-1 if axis < 0 else 1)
                add(u, a, b)
                add(u ^ abs(axis), sign * a, sign * b)
            else:
                add(u, 2 * b, a)
        values = nxt
    out = [(0, 0)] * size
    for u, (a, b) in values.items():
        out[u] = a * a + 2 * b * b, 2 * a * b
    return out


def positive_or_zero(a, b):
    if a >= 0:
        return b >= 0 or a * a >= 2 * b * b
    return b > 0 and a * a <= 2 * b * b


def cases():
    # Insert the unique dependent vector after j independent ones.
    for j in range(1, 4):
        for v in range(1, 1 << j):
            word = [1, 2, 4]
            word.insert(j, v)
            for gram, sign in itertools.product(range(8), (-1, 1)):
                yield tuple(word), gram, sign, j


def verify():
    file = Path(__file__).resolve().parents[1] / 'code' / 'four_t_exact_certificate.json'
    records = json.loads(file.read_text(encoding='utf8'))['reports']
    missing = set(cases())
    count = 0
    for rec in records:
        word = tuple(rec['word'])
        basis = rec['basis']
        dep = rec['dependent']
        m = rec['n']
        size = 4 ** m
        assert len(basis) == 3 and all(0 < x < size for x in basis)
        assert len({image(x, basis) for x in range(8)}) == 8
        gram = sum((phase(x, y) % 2) << i
                   for i, (x, y) in enumerate(itertools.combinations(basis, 2)))
        assert gram == rec['gramMask'] and m == (2 if gram else 3)
        missing.remove((word, gram, rec['sign'], dep))
        axes = [image(w, basis) for w in word]
        axes[dep] *= rec['sign']
        assert axes == rec['axes']
        terms = []
        for term in rec['mixture']:
            a, b, den = map(int, term['weight'])
            assert den > 0 and 16 % den == 0 and positive_or_zero(a, b)
            cols = term['symplecticColumns']
            assert len(cols) == 2 * m and all(0 < c < size for c in cols)
            for i, j in itertools.combinations(range(2 * m), 2):
                assert phase(cols[i], cols[j]) % 2 == int(i // 2 == j // 2)
            terms.append((cols, a * (16 // den), b * (16 // den)))
        assert sum(t[1] for t in terms) == 16 and sum(t[2] for t in terms) == 0
        for u in range(size):
            test = [(0, 0)] * size
            for cols, a, b in terms:
                v = image(u, cols)
                x, y = test[v]
                test[v] = x + a, y + b
            assert test == probabilities(axes, u, size), (word, gram, axes, u)
            count += size
    assert not missing and len(records) == 176 and count == 129536
    print('Verified', len(records), 'representatives and', count, 'transition entries.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Use a Python interpreter with assertions enabled.')
    verify()
