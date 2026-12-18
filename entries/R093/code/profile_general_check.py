"""Exact top Fourier Gram checks for profile_general.md, standard Python only.

The construction makes the query-index PSD blocks explicitly. It appends the
queried index, recomputes both harmonic traces from matrices, and evaluates
the final projected norm on each Hamming weight. No numerical optimization.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb, prod
from pathlib import Path
import json


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def rank(n, j):
    return comb(n, j) - (comb(n, j-1) if j else 0)


@lru_cache(None)
def kernel(n, j, distance):
    # Zonal harmonic projector entry on two j-sets at Johnson distance d.
    return F((-1)**distance * rank(n, j), comb(n, j)*comb(n-j, distance))


def sets(n, k):
    return tuple(frozenset(s) for s in combinations(range(n), k))


def harmonic(n, x, y):
    return kernel(n, len(x), len(x-y))


def lower(n, x, y):
    j = len(x)
    return sum(harmonic(n, x-{i}, y-{l}) for i in x for l in y)/(n-2*j+2)


def inner(A, B):
    return sum(a*b for row, line in zip(A, B) for a, b in zip(row, line))


def gram(S, entry):
    return [[entry(x, y) for y in S] for x in S]


def check_psd(matrix):
    # Exact Schur complements. A zero diagonal forces a zero remaining row.
    A = [line.copy() for line in matrix]
    for i in range(len(A)):
        c = A[i][i]
        check(c >= 0, "negative diagonal")
        if not c:
            check(not any(A[i][i:]), "nonzero row at a null pivot")
        else:
            for j in range(i+1, len(A)):
                scale = A[j][i]/c
                if scale:
                    for l in range(j, len(A)):
                        A[j][l] -= scale*A[i][l]
                        A[l][j] = A[j][l]


def invariant(M, S):
    data = {}
    for i, x in enumerate(S):
        for j, y in enumerate(S):
            d = len(x-y)
            check(M[i][j] == data.setdefault(d, M[i][j]), "permutation symmetry")


def one_case(n, T, t):
    N, t = F(n,2), F(t)
    S = sets(n, 1)
    old = gram(S, lambda x, y: F(int(x == y), n))
    X, Y = F(1, n), F(n-1, n)
    traces = [[str(X), str(Y)]]
    for j in range(2, T+1):
        k, R = j-1, N-j+1
        L = 2*R+2
        A = (R+1)**2-t**2
        z = (L-1)*t**4*X/A**2
        check(0 <= z <= Y, "feasible mixing mass")
        prev = S
        S = sets(n, j)
        ix = {s:i for i,s in enumerate(prev)}
        rem = [[old[i][l] - X*lower(n,x,y)/rank(n,k-1)
                - Y*harmonic(n,x,y)/rank(n,k)
                for l,y in enumerate(prev)] for i,x in enumerate(prev)]
        check_psd(rem)
        G = [[F(0) for _ in S] for _ in S]
        check_sum = [[F(0) for _ in prev] for _ in prev]
        a, b = 1+t**2/A, 1-(L-1)*t**2/A
        for i in range(n):
            def lifts(x):
                return [x-{i}] if i in x else [x-{u} for u in x]

            def block(x, y):
                first = sum(harmonic(n-1,u,v) for u in lifts(x) for v in lifts(y))
                first *= (b if i in x else a)*(b if i in y else a)*X
                first /= L*rank(n-1, k-1)
                second = (F(0) if i in x or i in y else
                          (Y-z)*harmonic(n-1,x,y)/rank(n-1,k))
                return (first+second+rem[ix[x]][ix[y]])/n

            B = gram(prev, block)
            if i == 0:
                check_psd(B)
            for p, row in enumerate(B):
                for q, value in enumerate(row):
                    check_sum[p][q] += value
            for p, x in enumerate(S):
                if i not in x:
                    continue
                for l, y in enumerate(S):
                    if i in y:
                        G[p][l] += B[ix[x-{i}]][ix[y-{i}]]
        check(check_sum == old, "index blocks sum to the previous top Gram")
        invariant(G, S)
        PX = gram(S, lambda x,y: lower(n,x,y))
        PY = gram(S, lambda x,y: harmonic(n,x,y))
        newX, newY = inner(G, PX), inner(G, PY)
        predictedX = F(L-2, L*L)*(L-1)*X*a*a + (Y-z)/(L-2)
        predictedY = F(L-3, L-2)*(Y-z)
        check((newX, newY) == (predictedX, predictedY), "two-trace recursion")
        X, Y, old = newX, newY, G
        traces.append([str(X), str(Y)])

    def profile(s):
        return prod((N-i)**2-s for i in range(T-1))

    H = sum((1/((N-i)**2-t*t) for i in range(T-1)), F(0))
    require_tangent = 1-t*t*H
    check(require_tangent >= 0, "supporting tangent has nonnegative intercept")
    r = N-T+1
    probs, tangent = [], []
    for w in range(n+1):
        neg = frozenset(range(w))
        chars = [(-1)**len(x & neg) for x in S]
        norm = sum(chars[i]*chars[j]*value
                   for i,row in enumerate(PX) for j,value in enumerate(row))
        top = sum(chars[i]*chars[j]*value
                  for i,row in enumerate(PY) for j,value in enumerate(row))
        prob = X * norm / rank(n,T-1)
        total = prob + Y * top / rank(n,T)
        s = (w-N)**2
        check(prob == profile(s)/profile(t*t)*s*(1+(r*r-t*t)*H)/(r*r),
              "penultimate harmonic acceptance profile on all weights")
        check(total == profile(s)/profile(t*t)*(1+(s-t*t)*H),
              "supporting tangent from joint acceptance of two harmonics")
        check(0 <= prob <= total <= 1, "probability range")
        probs.append(str(prob))
        tangent.append(str(total))
    return {"n": n, "T": T, "t": str(t), "traces_X_Y": traces,
            "penultimate_projection_by_weight": probs, "joint_projection_by_weight": tangent}


def main():
    cases = [one_case(n, T, t) for n, T, t in
             [(4, 2, 1), (6, 2, 2), (6, 3, 1), (8, 4, 1),
              (5, 2, 1), (7, 3, F(1,2)), (6, 2, 0), (7, 2, F(3,2))]]
    result = json.dumps({"passed": True, "exact_arithmetic": "Fraction",
                         "cases": cases}, indent=2) + "\n"
    Path(__file__).with_suffix(".json").write_text(result, encoding="utf-8")
    print(result, end="")


if __name__ == "__main__":
    main()
