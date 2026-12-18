"""Exact sign, Choi, Fourier and sample moment checks. Run with NumPy."""
from math import comb
from itertools import product
import numpy as np
import json
assert __debug__
I=np.eye(2,dtype=complex)
one=[I,np.array([[0,1],[1,0]]),np.array([[1,0],[0,-1]]),np.array([[0,-1j],[1j,0]])]
def op(v):
    p=np.array([[1]])
    for x in v:p=np.kron(p,one[x])
    return p
def coeff(n,w,s):
    return sum((-1)**j*3**(w-j)*comb(s,j)*comb(n-s,w-j) for j in range(min(w,s)+1))
def audit(n):
    d=2**n
    V=list(product(range(4),repeat=n))
    P=np.array([op(x) for x in V])
    flat=P.transpose(0,2,1).reshape(d*d,d*d).T
    assert np.array_equal(flat.conj().T@flat,d*np.eye(d*d))
    wt=lambda x:sum(v!=0 for v in x)
    cases=[]
    for w in range(1,n+1):
        J=[i for i,v in enumerate(V) if wt(v)==w]
        L=len(J);assert L==3**w*comb(n,w)
        # Build L/D times R from the reads on matrix units.
        M=np.einsum('aji,akl->ikjl',P[J],P[J],optimize=True)
        A=M.reshape(d*d,d*d)
        B=M.transpose(2,1,0,3).reshape(d*d,d*d)
        f=np.array([coeff(n,w,wt(x)) for x in V])
        g=np.array([(-1)**w*coeff(n,w,wt([3^v for v in x])) for x in V])
        assert np.array_equal(A@flat,flat*f)
        assert np.array_equal(B@flat,flat*g)
        # Direct sum over blocks
        U=M.transpose(0,2,1,3).reshape(-1,d,d)
        assert np.array_equal(sum(U@U.conj().transpose(0,2,1)),d*L*np.eye(d))
        assert np.array_equal(sum(U.conj().transpose(0,2,1)@U),d*L*np.eye(d))
        # For a complex test vector, sum actual Born weights over all bases.
        u=(np.arange(d)*5+1)%7+1j*((np.arange(d)*7+1)%5)
        X=np.outer(u,u.conj())
        rhs=sum(P[j]*np.trace(P[j]@X) for j in J)
        lhs=0;ns=0
        for dirs in product((1,2,3),repeat=n):
            sec=0
            for z in product((-1,1),repeat=n):
                eff=np.array([[1]])
                for a,b in zip(dirs,z):eff=np.kron(eff,I+b*one[a])
                # eff = d times one outcome projector
                assert np.array_equal(eff@eff,d*eff)
                raw=0
                for mask in range(1,1<<n):
                    if mask.bit_count()!=w:continue
                    v=tuple(dirs[i] if mask>>i&1 else 0 for i in range(n))
                    s=int(np.prod([z[i] for i in range(n) if mask>>i&1]))
                    raw+=s*P[V.index(v)]
                sec+=raw@raw
                lhs+=np.trace(eff@X)*raw;ns+=1
            assert np.array_equal(sec,d*comb(n,w)*np.eye(d))
        assert np.array_equal(lhs,d*3**(n-w)*rhs)
        cases.append(dict(w=w,words=L,block_eigenvectors=2*d*d,born_outcomes=ns,
                          mirror=g[V.index((3,)*n)].item()))
    return dict(n=n,cases=cases)
def main():
    checks=0
    for n in range(2,65):
        for w in range(1,n+1):
            vals=[coeff(n,w,s) for s in range(n+1)]
            assert vals[0]==comb(n,w)*3**w and 3*n*vals[1]==(3*n-4*w)*vals[0]
            for s in range(1,n):
                assert 3*(n-s)*vals[s+1]==(3*n-4*w-2*s)*vals[s]-s*vals[s-1]
                checks+=1
    return dict(status="ok",exact_recurrences=checks,cases=[audit(n) for n in range(1,5)])
if __name__=="__main__":print(json.dumps(main(),indent=2))
