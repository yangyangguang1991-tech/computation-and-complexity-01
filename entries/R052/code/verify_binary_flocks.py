"""binary. Exact finite checks for quadratic-form codes. Python 3, stdlib.

Run with python verify_binary_flocks.py. All output is one JSON document.
A field element is encoded by its polynomial's coefficients in base p,
least significant coefficient first. Forms are (A,B,C) for Ax^2+Bxy+Cy^2.
Enumeration supports the proofs, it does not prove a statement for all q.
"""
from collections import Counter
from itertools import combinations, product
import json


def check(condition, *context):
    if not condition:
        raise AssertionError(context)


class Field:
    def __init__(self, p, modulus):
        # modulus includes the leading 1, low coefficient first.
        e = len(modulus) - 1
        q = p**e
        self.p, self.e, self.q, self.F = p, e, q, range(q)
        self.modulus = modulus
        F = self.F
        check(p > 1 and all(p % i for i in range(2, p)), p)
        check(modulus[-1] == 1, modulus)
        digits = [tuple(x // p**j % p for j in range(e)) for x in F]

        def encode(coefs):
            return sum(c % p * p**i for i, c in enumerate(coefs))

        def mul(a, b):
            r = [0] * (2*e - 1)
            for i, x in enumerate(digits[a]):
                for j, y in enumerate(digits[b]):
                    r[i+j] += x*y
            for i in range(2*e - 2, e - 1, -1):
                for j in range(e):
                    r[i-e+j] -= r[i]*modulus[j]
            return encode(r[:e])

        self.add = [[encode(x+y for x, y in zip(digits[a], digits[b]))
                     for b in F] for a in F]
        self.mul = [[mul(a, b) for b in F] for a in F]
        # In this quotient ring, checking all nonzero elements are units
        # also checks the chosen modulus is irreducible.
        self.inv = [0] + [row.index(1) for row in self.mul[1:]]
        neg = [row.index(0) for row in self.add]
        self.sub = [[row[neg[b]] for b in F] for row in self.add]
        self.sq = [row[x] for x, row in enumerate(self.mul)]

    def trace(self, x):
        check(self.p == 2)
        s = 0
        for _ in range(self.e):
            s, x = self.add[s][x], self.sq[x]
        check(s in (0, 1))
        return s


def fisher(K):
    F, q, add, sub, mul, sq = K.F, K.q, K.add, K.sub, K.mul, K.sq
    squares = set(sq)
    w = h = next(t for t in F if t not in squares)
    first = [(t, 0, sub[0][mul[t][w]]) for t in F if sub[sq[t]][h] in squares]

    # Extension elements are b + a sqrt(w), stored as (b,a).
    def norm(z):
        b, a = z
        return sub[sq[b]][mul[w][sq[a]]]

    def times(z, z1):
        b, a = z
        d, c = z1
        return (add[mul[b][d]][mul[w][mul[a][c]]],
                add[mul[b][c]][mul[a][d]])

    extension = list(product(F, repeat=2))
    z0 = next(z for z in extension if norm(z) == sub[0][mul[w][h]])
    unit = [z for z in extension if norm(z) == 1]
    coset = {times(z0, times(z, z)) for z in unit}
    second = [(a, add[b][b], mul[w][a]) for b, a in sorted(coset)]
    check(len(first) == (q-1)//2 and len(unit) == q+1 and
          len(second) == (q+1)//2, q)
    return first + second, dict(omega=w, h=h, z0=z0)


def even_forms(K, standard=False):
    F, add, mul, sq = K.F, K.add, K.mul, K.sq
    c = next(x for x in F if K.trace(x) == 1)
    forms = []
    for u in F:
        # In F_q[omega]/(omega^2 + omega + c), write
        # r = 1/(u+omega) = a + omega*b, z = r + r^2 = G + omega*H.
        norm = add[add[sq[u]][u]][c]
        check(norm != 0)
        b = K.inv[norm]
        a = mul[add[u][1]][b]
        check(add[mul[u][a]][mul[c][b]] == 1 and
              add[add[mul[u][b]][a]][b] == 0, K.q, u)
        G, H = add[add[a][sq[a]]][mul[c][sq[b]]], add[b][sq[b]]
        if standard:
            G = H = 0
        forms.append((add[u][sq[H]], u, add[mul[c][u]][sq[G]]))
    return forms, dict(c=c)


def verify_forms(K, forms):
    q, F, add, sub, mul, sq = K.q, K.F, K.add, K.sub, K.mul, K.sq
    S = set(forms)
    check(len(S) == len(forms) == q, q)
    for f, g in combinations(forms, 2):
        a, b, c = (sub[x][y] for x, y in zip(f, g))
        # Evaluate every projective direction (1,t) and (0,1).
        check(c and all(add[add[a][mul[b][t]]][mul[c][sq[t]]] for t in F),
              q, f, g)
    # A set is an affine prime-field subspace iff its translate is
    # closed under addition. Supply a directly checkable counterexample.
    base = forms[0]
    for i, f in enumerate(forms):
        for j, g in enumerate(forms):
            u = tuple(sub[add[x][y]][z] for x, y, z in zip(f, g, base))
            if u not in S:
                return dict(i=i, j=j, f=f, g=g, base=base, missing_f_plus_g_minus_base=u)
    return None


def verify_code(K, forms):
    q, F, add, sub, mul, sq = K.q, K.F, K.add, K.sub, K.mul, K.sq
    points = list(product(F, repeat=2))
    planes = [tuple(add[add[a][mul[b][x]]][mul[c][y]] for x, y in points)
              for a, b, c in product(F, repeat=3)]
    quads = [tuple(add[add[mul[a][sq[x]]][mul[b][mul[x][y]]]][mul[c][sq[y]]]
                   for x, y in points) for a, b, c in forms]
    check(len(set(planes)) == q**3)
    # For each ordered pair of layers and each affine difference there
    # are q^3 ordered row pairs. Skip the diagonal, keep multiplicities.
    agreements = Counter()
    for i, f in enumerate(quads):
        for j, g in enumerate(quads):
            delta = tuple(sub[y][x] for x, y in zip(f, g))
            for k in range(int(i == j), len(planes)):
                n = (i == j) + sum(x == y for x, y in zip(delta, planes[k]))
                agreements[n] += q**3
    check(sum(agreements.values()) == q**4*(q**4-1), q)
    check(agreements[1] == q**4*(q*q+1)*(q-1) and set(agreements) == {1, q+1},
          q, agreements)

    rows = [(i,) + tuple(add[x][y] for x, y in zip(f, p))
            for i, f in enumerate(quads) for p in planes]
    check(len(set(rows)) == q**4, q)
    cols = list(zip(*rows))
    tested = 0
    # Enumerate every triple in each of the three concrete codes.
    for i, j, k in combinations(range(len(cols)), 3):
        counts = Counter(zip(cols[i], cols[j], cols[k]))
        check(len(counts) == q**3 and set(counts.values()) == {q}, q, i, j, k)
        tested += 1
    n = len(cols)
    return dict(length=n, rows=len(rows), ordered_pairs_by_agreement=dict(agreements),
                triples_checked=tested, triples_total=n*(n-1)*(n-2)//6,
                projection_multiplicity=q)


def main():
    cases = [(2, [1,1,1]), (2, [1,1,0,1]), (2, [1,1,0,0,1]),
             (2, [1,0,1,0,0,1]), (2, [1,1,0,0,0,0,1]),
             (2, [1,1,0,0,0,0,0,1]), (3, [1,0,1]), (3, [1,2,0,1]),
             (5, [2,0,1]), (7, [1,0,1])]
    cases.extend((p, [0,1]) for p in (5,7,11,13,17,19,23,29,31,37,41,43))
    result = []
    for p, modulus in sorted(cases, key=lambda pair: pair[0]**(len(pair[1])-1)):
        K = Field(p, modulus)
        q = K.q
        family = "standard" if q == 4 else "even" if p == 2 else "Fisher"
        forms, params = even_forms(K, standard=(q == 4)) if p == 2 else fisher(K)
        witness = verify_forms(K, forms)
        check((witness is None) == (q == 4), q, witness)
        record = dict(q=q, p=p, modulus=modulus, family=family, parameters=params,
                      form_pairs=q*(q-1)//2, directions_per_pair=q+1,
                      affine_over_prime_field=witness is None, witness=witness)
        if q in (4,5,8):
            record["code"] = verify_code(K, forms)
        result.append(record)
    print(json.dumps(dict(status="ok", cases=result), indent=2))


if __name__ == "__main__":
    main()

