"""Numerical cross-check only. Start at physical Pauli projectors, not the
polynomials or the block decomposition of schmidt_exact.py. Requires NumPy."""
from pathlib import Path
import json,itertools
import numpy as np
if not __debug__:raise SystemExit('do not disable assertions')
def outer(x,y=None):
    return np.outer(x.ravel(), (x if y is None else y).conj().ravel())
def kron(A,B):return np.kron(A,B)
def raw():
    I=np.eye(2)
    for a in [np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]:
        for sign in [1,-1]:
            Q=(I+sign*a)/2
            yield Q/3,3*Q-I
ops=list(raw())
pair=[(kron(a,b),kron(s,t)) for (a,s),(b,t) in itertools.product(ops,repeat=2)]
def T(rho):return sum(np.trace(p@rho)*outer(b) for p,b in pair).real
def rr(A,d=4):return A.reshape((d,)*4).transpose(0,2,1,3).reshape(d*d,d*d)
def trans(A):return A.reshape((4,)*4).transpose(1,0,3,2).reshape(16,16)
def H(x,y,z,m=1.5):
    return np.array([[x,0,0,z],[0,m,0,0],[0,0,m,0],[z,0,0,y]])
def state(t):return np.array([1,0,0,t])/np.sqrt(1+t*t)
ts=.02108966899362252882
X,Y,Z=1.848610321678192744,1.217376385451794076,.0000168410726789380152
h=H(X,Y,Z)
v=state(ts)
lam=np.trace(h@h)
M=T(outer(v))
vals,U=np.linalg.eigh(kron(h,h)-M)
assert np.max(abs(vals[:5]))<1e-12 and vals[5]>1e-6
# Reconstruct five orthogonal kernel directions by projecting a set of
# coordinate vectors onto the numerical nullspace of the full 16x16 matrix.
U=U[:,:5]
proj=U@U.T
ks=np.array([proj[:,i]/proj[i,i] for i in (0,1,4,6,9)])
assert np.max(abs(ks@ks.T*(1-np.eye(5))))<1e-8
K=ks.reshape(5,4,4)
coeff=np.stack([(b@h@b.T).ravel() for b in K]).T
# Transpose partners have the same weight. Enforce this at solve time.
fold=np.eye(3)[[0,1,1,2,2]]
pars,_,rank,_=np.linalg.lstsq(coeff@fold,h.ravel(),rcond=None)
w=fold@pars
assert min(w)>0 and rank==3 and np.linalg.norm(coeff@w-h.ravel())<1e-9
W=(ks.T*w)@ks
# Project away tiny asymmetries from the numerical eigensolver.
W=(W+trans(W)+W.T+trans(W.T))/4
assert np.linalg.norm(rr(W)@h.ravel()-h.ravel())<1e-9
assert abs(np.trace(W@M)-lam)<1e-10
worst=0
for t in list(np.linspace(0.,1.,1001))+[ts]:
    e=t-ts
    a=H(X-.0158778154836*e-.58*e*e,Y+.0241107368836*e+.69*e*e,Z+.00154*e+.03*e*e) if t<=.5 else H(1.87-.32*t,1.23+.32*t,.01)
    worst=min(worst,np.linalg.eigvalsh(kron(a,a)-T(outer(state(t))))[0])
    assert np.trace(a@a)<=lam+1e-11
assert worst>-1e-10
G=np.array([[0,1,0,0],[0,0,0,0],[-1,0,0,-.696],[0,.696,0,0]])
P=outer(G,K[0])
pairs=[(1,0),(0,2),(4,1),(2,3)]
D=np.stack([(K[i]@h@K[j].T).ravel() for i,j in pairs]).T
coeff=np.linalg.lstsq(D,(G@h@K[0].T).ravel(),rcond=None)[0]
R=sum(r*outer(K[i],K[j]) for r,(i,j) in zip(coeff,pairs))
assert np.linalg.norm(rr(P-R)@h.ravel())<1e-9
def square(A):return kron(A,A)
def expand(A):return sum(square(v) for v in [A,A.T,trans(A),trans(A.T)])
D4=expand(P)-expand(R)
E=3/(w[0]**2)*(square(outer(G))+square(outer(G.T)))
eta=1e-5
U4=square(W)+eta*D4+eta**2*E
H4=kron(h,h)
# Reorder (r1,c1,r2,c2) to (r1,r2,c1,c2) on both sides.
def perm(A):return A.reshape((4,)*8).transpose(0,2,1,3,4,6,5,7).reshape(256,256)
assert np.linalg.norm(rr(perm(D4),16)@H4.ravel())<1e-8
assert np.linalg.eigvalsh(U4)[0]>-1e-11
R4=rr(perm(U4),16)
assert np.max(abs(R4-R4.T))<1e-11
norm=max(abs(np.linalg.eigvalsh(R4)))
out=np.eye(4)[2]
v4=(kron(v,v)-eta*kron(out,out))/np.sqrt(1+eta**2)
# Direct 6^4 physical outcome sum. No use of the analytic expansion.
weights=[];bvec=[]
for (p,a),(q,b) in itertools.product(pair,repeat=2):
    weights.append(np.vdot(v4,kron(p,q)@v4).real)
    bvec.append(kron(a,b).ravel())
assert abs(sum(weights)-1)<1e-12 and min(weights)>-1e-14
bvec=np.array(bvec)
T4=bvec.T@(np.array(weights)[:,None]*bvec.conj())
assert np.max(abs(T4.imag))<1e-12
ratio=np.sum(perm(U4)*T4.real)/norm
gap=ratio-lam**2
assert 4e-10<gap<7e-10,gap
one=(11-np.sqrt(13))/4
one+=9/(4*one)
result=dict(note='Numerical check only. See schmidt_exact.py for exact arithmetic.',pair_root=ts,base1=one,
            base2=lam**.5,base4_witness=ratio**.25,pair_weights=w.tolist(),gap=gap,
            min_slack=worst,grid=1002,physical_outcomes=1296,dual_norm=norm,
            cross=coeff.tolist(),input_normalization=sum(weights),ratio=ratio)
print(json.dumps(result,indent=2))
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
