"""Independent check of the pairing witnesses from the six Pauli projectors. Uses NumPy solely
for array operations. Integer checks do not read pairing_exact.py."""
import json,itertools,math,sys
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
if not __debug__:raise SystemExit('keep assertions enabled')
p=Path(__file__).resolve().parent
def occ(v):
    return np.outer(v.ravel(),v.conj().ravel())
def choi():
    I=np.eye(2);X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1]);Y=-1j*Z@X
    J=np.zeros((8,8),complex)
    for A in (X,Y,Z):
        for sign in (1,-1):
            P=(I+sign*A)/2
            J+=np.kron(P.T/3,occ(3*P-I))
    F=np.kron(occ(I)/2,I)
    u=np.array([[0,1],[-1,0]])
    G=np.kron(occ(u)/2,I).reshape((2,)*6).transpose(0,2,1,3,5,4).reshape(8,8)
    U=np.kron(np.kron(u,I),u)
    S=np.zeros((8,8))
    for i in range(4):
        v=np.array([j.bit_count()==i for j in range(8)],float)
        S+=occ(v)/np.vdot(v,v)
    assert np.max(abs(J-2*F-1.5*U.T@S@U))<1e-12
    assert np.max(abs(F@G@F-F/4))<1e-12
    def power(M,s):
        e,V=np.linalg.eigh(M)
        return (V*e**s)@V.T
    id8=np.eye(8);A=id8+.8823924*F;B=id8-.5422307*G
    U=power(A,.5);V=power(A,-.5)
    M=U@power(V@B@V,.4)@U
    spec=np.linalg.eigvalsh(1.5*M-J)
    assert abs(spec[:4]).max()<1e-12 and spec[4]>0
    return spec.tolist()
def tx(ar,real,imag,n):
    # Apply the six-by-local-dimension transform at every site.
    x=ar.copy();y=x*0
    for j in range(n):
        x,y=np.tensordot(x,real.T,axes=(0,0))-np.tensordot(y,imag.T,axes=(0,0)),np.tensordot(y,real.T,axes=(0,0))+np.tensordot(x,imag.T,axes=(0,0))
    return x.ravel().tolist(),y.ravel().tolist()
def positive(A):
    # Fraction-free elimination on a symmetric integer matrix
    assert (A==A.T).all()
    d=1
    while len(A):
        t=A[0,0];assert t>0
        v=A[1:,0]
        G=t*A[1:,1:]-np.outer(v,v)
        assert (G%d==0).all()
        A=G//d;d=t
    return True
def run(n):
    file=json.loads((p/f'pairing_w{n}.json').read_text())
    d=1<<n
    H=np.array(file['H'],dtype=object);K=np.array(file['K'],dtype=object)
    a=np.array([file['c'][i.bit_count()] for i in range(d)],dtype=np.int64)
    # The first four rows encode X and Y eigenbras with their sqrt(2)
    # norm. Compensate for each unscaled Z row by a factor 2 after squaring.
    bras=np.array([[1,1],[1,-1],[1,-1j],[1,1j],[1,0],[0,1]])
    comp=np.array([1,1,1,1,2,2])
    B=np.array([(3*f*occ(v.conj())-2*np.eye(2)).ravel() for v,f in zip(bras,comp)])
    assert max(abs(a).tolist())*2**n<2**62
    assert max(abs(K).flat)*8**n<2**62
    re,im=tx(a.reshape([2]*n),bras.real.astype('int64'),bras.imag.astype('int64'),n)
    weights=[(x*x+y*y)*int(f) for x,y,f in zip(re,im,comp if n==1 else __import__('functools').reduce(np.kron,[comp]*n))]
    norm=sum(x*x for x in a.tolist())
    assert sum(weights)==norm*6**n
    val=0
    bt=B.real.astype('int64');bi=B.imag.astype('int64')
    V=np.zeros((d,d),object)
    for M in K:
        assert (M==M.T).all() or (M==-M.T).all()
        V+=M@H@M.T
        v=M.astype('int64').reshape([2]*(2*n)).transpose([k for j in range(n) for k in [j,n+j]]).reshape([4]*n)
        re,im=tx(v,bt,bi,n)
        val+=sum(w*(x*x+y*y) for x,y,w in zip(re,im,weights))
    ratio=Q(val,24**n*norm)
    q=np.arange(d).reshape([2]*n)
    av=np.zeros_like(V)
    for pi in itertools.permutations(range(n)):
        k=q.transpose(pi).ravel()
        assert (H==H[np.ix_(k,k)]).all()
        av+=V[np.ix_(k,k)]
    S=ratio*math.factorial(n)/Q(file['base'])**n
    assert positive(H) and positive(S.numerator*H-S.denominator*av)
    return dict(block=n,outcomes=6**n,trace=str(ratio),bound=file['base'],positive=True)
if __name__=='__main__':
    refs=json.loads((p/'pairing_exact.json').read_text())['witnesses']
    report=[run(row['n']) for row in refs]
    assert all(r['trace']==q['trace'] and r['bound']==q['base_strict_lower'] for r,q in zip(report,refs))
    checks=dict(records=report,all_outcomes=sum(x['outcomes'] for x in report),cross_check=True,
                geometric_mean_spectrum=[round(x,12) for x in choi()])
    print(json.dumps(checks,indent=2))
    (p/'pairing_direct.json').write_text(json.dumps(checks,indent=2)+'\n',encoding='utf8')
