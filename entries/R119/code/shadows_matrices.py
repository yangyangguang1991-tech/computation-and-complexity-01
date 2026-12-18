"""Independent numerical and integer checks for the shadow variance proof.
Requires only numpy and the standard library. No downloads; assertions required."""
from pathlib import Path
from math import comb
from itertools import product
import numpy as np
import json
if not __debug__: raise RuntimeError("assertions required")
I,X,Y,Z=P=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])])
def prod(items):
    out=np.array([[1]])
    for f in items:out=np.kron(out,f)
    return out
def v(x):return x.reshape(-1)
def outer(x):return np.outer(x,x.conj())
def ok(x,y):assert np.allclose(x,y,atol=1e-10,rtol=1e-11),np.max(abs(x-y))
records=[((I+t*M)/6,(I+3*t*M)/2) for M in [X,Y,Z] for t in [-1,1]]
def calc(r,A):
    n=len(A).bit_length()-1
    mom=np.zeros(3)
    for E in product(records,repeat=n):
        w=np.trace(r@prod(p[0] for p in E)).real
        g=np.trace(A@prod(p[1] for p in E)).real
        mom+=w*np.array([1,g,g*g])
    ok(mom[:2],[1,np.trace(r@A).real])
    return mom[2],mom[2]-mom[1]**2
def T(r):
    return sum(np.trace(M@r)*outer(v(H)) for M,H in records)
J=sum(np.kron(M.T,outer(v(H))) for M,H in records)
proj=np.kron(outer(v(I))/2,I)
gap=1.5*np.eye(8)+.5*proj-J
ok(np.linalg.eigvalsh(J),[0]*2+[1.5]*4+[2]*2)
ok(np.linalg.eigvalsh(gap),[0]*6+[1.5]*2)
ok(J@proj,2*proj)
ok(sum(np.outer(v(H),v(M).conj()) for M,H in records),np.eye(4))
rho0=(I+Z)/2
ok(T(rho0),np.array([[3,0,0,-1],[0,3,0,0],[0,0,3,0],[-1,0,0,1]])/2)
a=(11-np.sqrt(13))/4;b=2.25/a
d=np.diag(np.sqrt([a,b]))
g=np.kron(d,d)-T(rho0)
ok(np.linalg.eigvalsh(g),[0,0,0,a+b-2])
test=[]
for t in [.7,.8]:
    z=(1-t)/4
    A=z*sum(prod(Z if i==j else I for i in range(3)) for j in range(3))
    A+=(1-3*z)*prod([Z]*3)
    for i in range(1,7): A[i,7-i]=-np.sqrt(1-t*t)
    ok(A@A,np.eye(8)); ok(A.trace(),0)
    h=prod([(I+.6*Z+.8*X)/2]*3)
    mixture=(prod([rho0]*3)+prod([(I-Z)/2]*3))/2
    vals=[calc(r,A) for r in (mixture,h)]
    if t==.7:ok(vals[0],[1107/40]*2)
    else:ok(vals[1],[27+63/625,27+63/625-(27/625)**2])
    test.append(vals)
# Independent check of the mask signs and shell-return probability by explicit
# matrix entries, including permutations of tensor index order.
def mask_check(n,m,h):
    N=2**n; d=2*h;r=n-d;i=m-h
    D=comb(m,h)*comb(n-m,h)
    masks=[p for p in range(N) if p.bit_count()==d]
    shell=[p for p in range(N) if p.bit_count()==m]
    G=np.zeros((N,N),dtype=np.int64)
    for p in masks:
        for x in shell:
            y=x^p
            if y.bit_count()==m:
                G[x,y]=(-1)**((x&~p).bit_count()+((p*12713)%37))
    assert np.array_equal(G,G.T) and not G.trace()
    assert np.all(((G@G).diagonal())[shell]==D)
    assert np.linalg.norm(G,ord=2)**2<=4*n*D+1e-7
    # Apply the integer 2T by tensor contractions without constructing 4^n x 4^n.
    S=np.rint(2*T(rho0).real).astype(np.int64)
    order=np.ravel(np.column_stack((np.arange(n),np.arange(n,2*n))))
    u=G.reshape([2]*(2*n)).transpose(order).reshape([4]*n)
    w=u
    for q in range(n):
        w=np.moveaxis(np.tensordot(S,w,axes=(1,q)),0,q)
    raw=int(np.sum(u*w))
    emp=comb(n,m)*D*3**d*sum(comb(i,j)*comb(r-i,j)*3**(r-i-j) for j in range(1+min(i,r-i)))
    assert raw==emp
    if n<=4:ok(calc(prod([rho0]*n),G),[raw/2**n]*2)
    return [n,m,d,raw]
cases=[mask_check(n,m,h) for n in range(2,9) for m in range(1,n) for h in range(1,1+min(m,n-m))]
rng=np.random.default_rng(98)
worst=0
for n in range(1,4):
    for rep in range(12):
        D=2**n
        v1=rng.standard_normal((D,D))+1j*rng.standard_normal((D,D))
        w,V=np.linalg.eigh(v1+v1.conj().T);A=(V*np.sign(w))@V.conj().T
        x=rng.standard_normal(D)+1j*rng.standard_normal(D);r=outer(x)/np.vdot(x,x)
        val=calc(r,A)[0]
        assert val<=3.25**n+1e-9
        if n<=2:assert val<=3**n+1e-9
        worst=max(worst,val/(3.25**n))
res=dict(k3=test,choi=np.round(np.linalg.eigvalsh(J),8).tolist(),slack=np.round(np.linalg.eigvalsh(gap),8).tolist(),product_base=a+b,shell_count=len(cases),shell=cases,random_states=36,random_ratio=worst)
Path(__file__).with_suffix('.json').write_text(json.dumps(res,indent=2)+'\n',encoding='utf8')
print({k:z for k,z in res.items() if k!='shell'})
