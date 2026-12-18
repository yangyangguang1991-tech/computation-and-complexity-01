"""Run with Python >= 3.10. Integer and prime-field tests for small instances.
A real representative X^x Z^z is used for each Pauli instead of i^|x&z| X^x Z^z.
This multiplies each test by a phase, and rephases individual auxiliary branches,
which preserves the complete auxiliary observable span. For the sign checks we
independently put the Hermitian phases back in. No other file is read.
"""
from functools import reduce
from itertools import product
from operator import xor
from math import comb
import json

assert __debug__
m = 3
N = 1 << m
M = N*N
V = range(M)
Q = range(N)
mask = N - 1


def dot(a, b):
    return (a & b).bit_count() & 1


def sym(a, b):
    return dot(a >> m, b) ^ dot(b >> m, a)


def chi(a, b):
    return 1 - 2*sym(a, b)


def wt(a):
    return ((a & mask) | (a >> m)).bit_count()


def shift(a, x):
    return (a & mask) ^ x


def sign(a, x):
    return 1 - 2*dot(a >> m, x)


def phase(a):
    return ((a & mask) & (a >> m)).bit_count() % 4


def graph(i):
    return (1 << i) | ((mask ^ (1 << i)) << m)


def fourier(L, T):
    # F[n] is the unnormalised character sum on a single shell. Test directly
    # that sum_y Z_s(y) chi_a(y)/M vanishes except in s+T, and use Parseval.
    checked = 0
    for weight in range(m+1):
        support = {x for x in V if wt(x) == weight}
        card = len(support)
        assert card == comb(m, weight)*3**weight
        F = [sum(chi(a, x) for x in support) for a in V]
        assert sum(y*y for y in F) == M*card
        for a in V:
            h = wt(a)
            assert abs(F[a])*(3*m)**h <= card*(3*m-2*weight)**h
        for s in V:
            z = [sum(chi(s, v) for v in L if (y ^ v) in support) for y in V]
            for a in V:
                left = sum(z[y]*chi(a, y) for y in V)
                assert left == (F[a]*len(L) if (s ^ a) in T else 0)
                checked += 1
            assert M*sum(u*u for u in z) == len(L)**2 * sum(F[s ^ t]**2 for t in T)
    return checked


def rows_for(labels, y, B):
    # All block equations Tr(P H_ij), using elementary auxiliary matrices.
    # H_ij=U_i V_j^T + W_i U_j^T. Unknowns are V and W in row-major order.
    rank = len(B[0])
    size = N*rank
    width = size*len(y)
    for a in sorted(labels):
        left = []
        right = []
        for u in y:
            # U_i=R_u B. left=R_a U_i, right=R_a^T U_i.
            l = []
            r = []
            for x in Q:
                x1 = shift(a, x)
                for c in B[shift(u, x1)]:
                    l.append(sign(a, x1)*sign(u, x1)*c)
                    r.append(sign(a, x)*sign(u, x1)*c)
            left.append(l)
            right.append(r)
        for j in range(len(y)):
            for i in range(len(y)):
                coeff = {j*size+p:x for p,x in enumerate(left[i])}
                coeff.update({width+i*size+p:x for p,x in enumerate(right[j])})
                yield coeff


def rank_mod(rows, prime=1009):
    # A nonzero minor over F_1009 is also nonzero over the complex numbers.
    pivots = {}
    for v in rows:
        while v:
            i = min(v)
            x = v[i] % prime
            if not x:
                del v[i]
                continue
            if i not in pivots:
                u = pow(x, -1, prime)
                pivots[i] = {k:z*u % prime for k,z in v.items() if z % prime}
                break
            for k,z in pivots[i].items():
                a = (v.get(k, 0) - x*z) % prime
                if a:
                    v[k] = a
                else:
                    v.pop(k, None)
    return len(pivots)


def setup(k, y):
    # Stabilizer of the 3-vertex complete graph with only m-k generators.
    L = {reduce(xor, (graph(i) for i in range(m-k) if dot(1<<i, a)), 0)
         for a in range(1<<(m-k))}
    T = {a for a in V if not any(sym(a, l) for l in L)}
    assert len(T)*len(L) == M and L <= T
    sx = sorted(L)
    diag = sorted(T)
    settings = {a: {v for v in V if wt(v)+wt(v ^ a) == m} for a in V if wt(a) == m}
    assert len(settings) == 3**m and all(len(s) == N for s in settings.values())
    # All logical basis tests for the stress and all auxiliary cross terms.
    need = {graph(i) for i in range(m-k)} | {0}
    for i in range(m-k,m):
        need.update({a ^ graph(i) for a in need})
    need.update(i ^ j for i in y for j in y)
    def conditions(observables):
        if not need <= observables:
            return False
        for i,u in enumerate(y):
            for z in V:
                if (z ^ u) in T:
                    continue
                for j,v in enumerate(y):
                    if i == j:
                        continue
                    a = z ^ v
                    if len({sym(z ^ u, b) for b in sx if a ^ b in observables}) == 2:
                        break
                else:
                    return False
        return all(2*sum(any((a ^ u ^ v ^ b) in observables for b in sx)
                         for j,v in enumerate(y) if j != i) > len(y)
                   for a in diag for i,u in enumerate(y))
    chosen = sorted(settings)
    for a in sorted(settings):
        others = set().union(*(settings[u] for u in chosen if u != a))
        if conditions(others):
            chosen.remove(a)
    labels = set().union(*(settings[u] for u in chosen))
    assert conditions(labels)
    return L,T,chosen,labels
def verify(k, r, y):
    d = len(y)
    D = d*N
    L,T,settings,labels = setup(k,y)
    transforms = fourier(L,T)
    # Basis vectors graph(z), z labelling stabilizer and logical eigenvalues.
    G = [[(-1)**(comb(x.bit_count(), 2)+dot(x,z)) for z in Q] for x in Q]
    for i in range(m):
        a = graph(i)
        for x,z in product(Q,repeat=2):
            assert sign(a,x)*G[x][z] == (-1)**dot(1<<i,z)*G[shift(a,x)][z]
    assert all(sum(G[x][z]*G[x][w] for x in Q) == N*(z==w) for z,w in product(Q,repeat=2))
    B = [[G[x][z<<(m-k)] for z in range(r)] for x in Q]
    U = [[sign(a,shift(a,x))*v for v in B[shift(a,x)]] for a in y for x in Q]
    assert all(sum(row[i]*row[j] for row in U) == D*(i==j) for i,j in product(range(r),repeat=2))
    # For every ordered pair and every same-coset translation, restore the i^phase
    # convention. If P_{a+b}=i^e P_a P_b, the new left/right ratio has sign
    # (-1)^(e+[y_i+y_j,b]); P_b may differ from S_b by an irrelevant real sign.
    cases = opposite = 0
    for a in labels:
        for b in L:
            if a ^ b not in labels:
                continue
            e = (phase(a^b)-phase(a)-phase(b)-2*dot(a>>m,b)) % 4
            for u,v in product(y,repeat=2):
                left = (e+2*sym(u,b)) % 4
                right = (-e+2*sym(v,b)) % 4
                bit = sym(a^u^v,b)
                assert (left-right) % 4 == 2*bit
                cases += 1
                opposite += bit
    assert opposite > 0
    # Direct sparse Jacobian rank without using Fourier recovery.
    rank = rank_mod(rows_for(labels,y,B))
    assert rank == 2*D*r-r*r
    # Build the explicit integer stress, scaled by N, as a sum of PSD terms.
    eig = [2*(z % (1<<(m-k))).bit_count()+int((z>>(m-k))>=r) for z in Q]
    O0 = [[sum(G[i][z]*G[j][z]*eig[z] for z in Q) for j in Q] for i in Q]
    omega = [[0]*D for _ in range(D)]
    for i,u in enumerate(y):
        for j,v in enumerate(y):
            star = ((d-1 if i==0 else 1) if i==j else -int(i==0 or j==0))
            for a,b in product(Q,repeat=2):
                val = (O0[a][b] if i==j else 0) + N*star*(a==b)
                omega[N*i+shift(u,a)][N*j+shift(v,b)] = sign(u,a)*sign(v,b)*val
    assert all(omega[i][j] == omega[j][i] for i,j in product(range(D),repeat=2))
    assert all(sum(row[j]*U[j][a] for j in range(D)) == 0 for row in omega for a in range(r))
    stress_rank = rank_mod(({j:t for j,t in enumerate(row) if t} for row in omega))
    assert stress_rank == D-r
    # Each unmeasured coefficient in each block of omega must vanish.
    for a in set(V)-labels:
        for i,j in product(range(d),repeat=2):
            assert sum(sign(a,x)*omega[N*i+shift(a,x)][N*j+x] for x in Q) == 0
    # Negative control: if all settings read Z on the most significant auxiliary
    # bit, e^(i theta) on its 1-branch is invisible. Differentiate at theta=0
    # and divide by i. The real antisymmetric commutator is nonzero and lies in
    # the complex tangent; it has zero blocks wherever that bit is equal.
    derivative = [[(int(i>=D//2)-int(j>=D//2))*sum(u*v for u,v in zip(U[i],U[j]))
                   for j in range(D)] for i in range(D)]
    assert any(any(row) for row in derivative)
    assert all(derivative[i][j]==0 for i,j in product(range(D),repeat=2)
               if (i>=D//2)==(j>=D//2))
    return dict(k=k,r=r,dimension=D,shifts=y,base_settings=settings,
                basis_count=len(settings)*3**(d.bit_length()-1),labels=len(labels),
                fourier_identities=transforms,paired_tests=cases,opposite=opposite,
                complex_rank_mod_prime=rank,stress_rank=stress_rank,
                unmeasured_block_coefficients_zero=(M-len(labels))*d*d,
                negative_control='nonzero invisible phase derivative',
                stress_times_8=omega)

if __name__ == '__main__':
    instances = [verify(1,2,[0,3,22,41]),verify(2,3,[2,25,34,53])]
    print(json.dumps(dict(status='ok',m=m,prime=1009,
                          note='Small exact tests, no claim of asymptotic size at m=3.',
                          instances=instances),indent=2))
