"""Finite checks for the spectrum purity manuscripts.

Run with Python 3.11+, NumPy and SymPy. No files are read or written.
The rational checks are exact. The frame checks use fixed random seeds
and floating-point tolerances. These tests do not prove asymptotic claims.
"""
from fractions import Fraction as R
from itertools import permutations, combinations

from math import prod
import numpy as np
import sympy as sp


def weights(nodes, order):
    """Derivatives of the elementary Lagrange basis, using rationals."""
    s = tuple(map(R, nodes))
    assert len(s) == len(set(s)) and 0 in s and order in (1, 2)
    out = {}
    for x in s:
        if x:
            others = tuple(y for y in s if y and y != x)
            slope = prod((y / (y - x) for y in others), start=R(1)) / x
            out[x] = slope if order == 1 else -2 * slope * sum(1/y for y in others)
    out[R(0)] = -sum(out.values())
    return out


def moment(coeff, k):
    return sum(c * x**k for x, c in coeff.items())


def check_grids():
    print("Grid checks (exact for every tested monomial)")
    print("r | L1 second moment bounds for positive first, symmetric first, positive second")
    for r in (3, 8, 16, 32, 64, 128):
        plus = [0, 2, 3] + [i*i for i in range(1, r+1)]
        center = list(range(-r, r+1)) + [R(s, j) for s in (-1, 1) for j in (2, 3)]
        u, v, w = weights(plus, 1), weights(center, 1), weights(plus, 2)
        for rule, order in ((u, 1), (v, 1), (w, 2)):
            for k in range(len(rule)):
                assert moment(rule, k) == (order if k == order else 0)
        bounds = tuple(sum(abs(c)*(1+x*x) for x,c in g.items()) for g in (u, v, w))
        assert all(c < 1024 for c in bounds)
        print(f"{r:3d} | " + " ".join(f"{float(b):.8f}" for b in bounds))
        # Verify both pulse formulas exactly on a noncommuting Hermitian pair.
        if r == 8:
            z, t, x, y = sp.symbols('z t x y')
            h = sp.Matrix([[1, 1-sp.I], [1+sp.I, -1]])
            k = sp.Matrix([[0, sp.I], [-sp.I, 0]])
            a, b, theta = sp.Rational(2,7), sp.Rational(1,5), sp.Rational(3,4)
            # Pick a nonzero quadratic correction in a third dimension.
            h, k = sp.diag(h, 0), sp.diag(k, 0)
            k[0,2] = k[2,0] = 1
            kc = k*k - sp.eye(3)*sp.trace(k*k)/3
            origin = sp.diag(1, 2, 3)/6
            def test(matrix):
                return sp.trace(matrix**4) + sp.trace(matrix**2)**2 + sp.trace(matrix**3)
            raw = test(origin + z*h + t*k)
            cross = sp.diff(raw,z,t).subs({z:0,t:0})
            diag = sp.diff(raw,z,2).subs({z:0,t:0})
            assert cross != 0 and diag != 0
            poly = sp.Poly(test(origin+a*x*h+b*y*k+theta*b*b*y*y*kc),x,y)
            got = sum(coef * moment(u, i) * moment(v, j) for (i,j),coef in poly.terms())
            assert sp.simplify(got - a*b*cross) == 0
            p = sp.Poly(test(origin+a*x*h),x)
            got = sum(coef * moment(w,i) for (i,),coef in p.terms())
            assert sp.simplify(got - a*a*diag) == 0
            print(f"    pulse coefficients after interpolation: cross={a*b*cross}, diagonal={a*a*diag}")



def mm(a,b):
    ar,ai=a
    br,bi=b
    return ar@br-ai@bi, ar@bi+ai@br


def tr(a):
    real,imag=a
    return sp.Integer(np.trace(real))+sp.I*sp.Integer(np.trace(imag))


def wick(matrices):
    """Direct Gaussian Wick sum organized by the cycle containing index 0."""
    if not matrices:
        return sp.Integer(1)
    size = len(matrices)
    ans = sp.Integer(0)
    for count in range(size):
        for seq in permutations(range(1, size), count):
            mat = matrices[0]
            for i in seq:
                mat = mm(mat,matrices[i])
            rest = tuple(matrices[i] for i in range(1,size) if i not in seq)
            ans += tr(mat)*wick(rest)
    return sp.expand(ans)


def check_gaussian():
    print("Gaussian moments via exact complex Wick cycles")
    rng = np.random.default_rng(580121)
    h = []
    for _ in range(6):
        a,b=(rng.integers(-2,3,(3,3)).astype(object) for _ in range(2))
        a,b=a+a.T,b-b.T
        h.append((3*a-np.trace(a)*np.eye(3,dtype=int).astype(object),3*b))
    for n in range(2,7):
        mats = tuple(h[:n])
        left = n*wick(mats)
        second, third = 0, 0
        for i,j in permutations(range(n),2):
            rest = tuple(mats[k] for k in range(n) if k not in (i,j))
            second += tr(mm(mats[j],mats[i]))*wick(rest)
        for i,j,k in permutations(range(n),3):
            rest = tuple(mats[l] for l in range(n) if l not in (i,j,k))
            third += wick((mm(mm(mats[k],mats[j]),mats[i]),)+rest)
        second, third = sp.expand(second), sp.expand(third)
        assert sp.expand(left-second-third) == 0
        print(f"degree {n}: derivative {left} = second {second} + third {third}")


def hermitian_basis(dim):
    ans = []
    for i in range(dim-1):
        row = np.zeros(dim)
        row[:i+1], row[i+1] = 1, -(i+1)
        ans.append(np.diag(row)/np.linalg.norm(row))
    for i,j in combinations(range(dim),2):
        for a in (1,1j):
            u = np.zeros((dim,dim),complex)
            u[i,j],u[j,i] = a, np.conj(a)
            ans.append(u/np.sqrt(2))
    return np.stack(ans)


def coords(h, matrix):
    return np.einsum('aij,...ji->...a',h,matrix).real


def assert_close(lhs,rhs,tol=2e-11):
    err = np.max(np.abs(lhs-rhs))
    if err > tol:
        raise ValueError(f"Numerical discrepancy {err:.3e}")
    return err


def check_pinching():
    d = 7
    h = hermitian_basis(d)
    groups = (list(range(4)),[4,5],[6])
    keep = np.zeros((d,d))
    cost = 0
    total = np.zeros((len(h),len(h)))
    def atom(p, c):
        nonlocal cost
        u = coords(h,p)
        total[:] += c*np.outer(u,u)
        cost += abs(c)
    eye = np.eye(d,dtype=complex)
    for block in groups:
        keep[np.ix_(block,block)] = 1
        for i in block:
            atom(np.outer(eye[i],eye[i]),1)
        for i,j in combinations(block,2):
            for a in (1,1j):
                ps = []
                for sign in (-1,1):
                    v = (eye[i]+sign*a*eye[j])/np.sqrt(2)
                    ps.append(np.outer(v,v.conj()))
                    atom(ps[-1],1)
                atom((ps[0]+ps[1])/2,-2)
    exact = coords(h,h*keep)
    err = assert_close(total,exact)
    assert cost <= 4*d*max(map(len,groups))
    print(f"Pinching of 4+2+1: weight {cost}, max matrix error {err:.3g}")


def check_frames():
    rng = np.random.default_rng(580122)
    d, senders, outcomes = 3, 4, 5
    h = hermitian_basis(d)
    frames, distributions = [], []
    for _ in range(4):
        wts, rows = [], []
        for _ in range(senders):
            g = rng.normal(size=(outcomes,d)) + 1j*rng.normal(size=(outcomes,d))
            q = np.linalg.qr(g)[0]
            effects = np.einsum('yi,yj->yij',q.conj(),q)
            w = np.trace(effects,axis1=1,axis2=2).real
            rays = effects/w[:,None,None]
            wts.append(w/(d*senders))
            rows.append(coords(h,rays))
        wts, rows = np.concatenate(wts), np.concatenate(rows)
        f = (rows.T*wts)@rows
        assert_close(wts@rows,np.zeros(len(h)))
        assert np.linalg.eigvalsh(f)[-1] <= 1/d+1e-12
        frames.append(f)
        distributions.append((wts,rows))
    pi = np.array([.67,.2,.1,.03])
    beta = np.sum(np.sqrt(pi))**2
    mix = np.sqrt(pi/beta)
    f = sum(t*u for t,u in zip(mix,frames))
    wt = np.concatenate([t*w for t,(w,_) in zip(mix,distributions)])
    x = np.concatenate([rows for w,rows in distributions])
    M = d*f
    ident = np.eye(len(h))
    m = 7
    r = np.linalg.matrix_power(ident-M,m)
    op = sum(np.linalg.matrix_power(ident-M,i) for i in range(m))
    y = x@op.T
    err = assert_close((x.T*wt)@y,(ident-r)/d)
    assert np.max(np.einsum('ia,ab,ib->i',y,M,y)) <= m + 1e-10
    ymat = np.einsum('ia,ajk->ijk',y,h)
    second = np.einsum('n,nij,njk->ik',wt,ymat,ymat)
    assert np.linalg.eigvalsh(second)[-1] <= m*m/d + 1e-10
    left = sum(p*np.trace(fi@r@fi@r) for p,fi in zip(pi,frames))
    mid = beta*np.trace(f@r@f@r)
    right = beta/(d*(2*m+1))
    assert left <= mid + 1e-11 and mid <= right+1e-11
    print(f"Four unequal seeds: frame cross error {err:.3g}; residual {left:.6g} <= {mid:.6g} <= {right:.6g}")


if __name__ == '__main__':
    check_grids()
    check_gaussian()
    check_pinching()
    check_frames()
    print("All finite checks passed. Asymptotic claims still require the proofs.")
