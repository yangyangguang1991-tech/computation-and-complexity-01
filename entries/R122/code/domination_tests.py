"""Independent checks. No algebra software or external data, Python 3.10+."""
import json
from itertools import product
from collections import Counter,defaultdict
from pathlib import Path
from fractions import Fraction as Q
if not __debug__:raise RuntimeError('Enable assertions')
def reduce_span(seq):
    b={}
    for y in seq:
        while y:
            i=y.bit_length()
            if i not in b:b[i]=y;break
            y^=b[i]
    return b
def rank(A,p):
    A=[list(r) for r in A]
    i=0
    for c in range(len(A[0])):
        r=next((j for j in range(i,len(A)) if A[j][c]%p),None)
        if r is None:continue
        A[i],A[r]=A[r],A[i]
        row=A[i]=[a*pow(A[i][c],-1,p)%p for a in A[i]]
        for j in range(i+1,len(A)):
            if A[j][c]%p:A[j]=[(a-A[j][c]*x)%p for a,x in zip(A[j],row)]
        i+=1
    return i
def x_check():
    # Unnormalized flag- graph has four entries of weight 1. Flag+ has two of sqrt(2).
    # Nonzero minors of the row-rescaled matrices are proved over F_101.
    n=5
    orbit={0,7,12,11}
    # row incidence of columns 01,01,11,10. The third row mask is 7 xor 12.
    reps=[];pairs=[]
    for y in range(16):
        if y==min(y^x for x in orbit):reps.append({y^x for x in orbit})
        if y<8:pairs.append({y,y^15})
    s=lambda y: (-1)**((y&3).bit_count())
    code=[]
    for h in reps:
        g=next(u for u in pairs if s(min(u))!=s(min(h)))
        pairs.remove(g)
        code.append(g|{y+16 for y in h})
    assert len(set.union(*code))==24
    S=[]
    for g in code:
        for j in [0,1,2,4,8,16]:
            v=[(-1 if y&j else 1) if y in g else 0 for y in range(32)]
            if j:assert sum((2 if y<16 else 1)*z for y,z in enumerate(v))==0
            S.append(v)
    assert rank(S,101)==24 and rank([row[:16] for row in S],101)==8
    return dict(K=len(code),span=24,flag_minus=16,sets=[sorted(g) for g in code])
def classical(q,m,b,d,C,extra):
    # q prime in the finite tests. Word data are in x[0:L] and y=x[L:].
    U=[v for v in product(range(q),repeat=m) if next((a for a in v if a),0)==1]
    D=[(0,)*d]+[tuple(a*(k==j) for k in range(d)) for j in range(d) for a in range(1,q)]
    A=list(product(U,range(q),D))
    A+=A[:extra]
    L=len(A);n=L+b
    # In the tests b=1 or b=q+1, the Hamming check columns in dimension one or two.
    R=[v for v in product(range(q),repeat=1 if b==1 else 2) if next((a for a in v if a),0)==1]
    assert len(R)==b
    assert all(min(sum(x!=y for x,y in zip(v,z)) for z in C)<=1 for v in product(range(q),repeat=d))
    code=set()
    for x in product(range(q),repeat=L):
        if any(sum(t*r[0][j] for t,r in zip(x,A))%q for j in range(m)):continue
        a=sum(t*r[1] for t,r in zip(x,A))%q
        z=tuple(sum(t*r[2][j] for t,r in zip(x,A))%q for j in range(d))
        for y in product(range(q),repeat=b):
            ok=sum(y)%q==a if z in C else all(sum(t*r[j] for t,r in zip(y,R))%q==0 for j in range(len(R[0])))
            if ok:code.add(sum(t*q**k for k,t in enumerate(x+y)))
    hits=bytearray(q**n)
    for c in code:
        hits[c]=1
        for j in range(n):
            a=(c//q**j)%q
            for u in range(q):
                if u!=a:
                    y=c+(u-a)*q**j
                    assert y not in code
                    hits[y]=1
    assert all(hits)
    expected=q**n*(Q(len(C),q**(m+1+d))+(1-Q(len(C),q**d))/(q**m*(1+(q-1)*b)))
    assert len(code)==expected
    return dict(q=q,n=n,extra=extra,centres=len(code),covered=len(hits))
omega=[0,2,3,1]
def multiple(z):
    return sum(omega[(z>>j)&3]<<j for j in range(0,z.bit_length(),2))
def pspace(Q):
    P=set()
    for a in range(1,Q):
        w=multiple(a)
        P.add(min(a,w,w^a))
    return sorted(P)
def audit(cols,nu,size,cover=True):
    S=set(cols)
    if nu==3:
        # alternating commutator matrix directly as xor of outer products
        mask=[0]*size.bit_length()
        for a in cols:
            b=multiple(a)
            for i in range(len(mask)):
                if (a>>i)&1:mask[i]^=b
                if (b>>i)&1:mask[i]^=a
            S.update((b,b^a))
        assert not any(mask)
    assert 0 not in S and len(reduce_span(S))==size.bit_length()-1
    if cover:assert S==set(range(1,size))
    return S
def auxiliary(Q,nu):
    if nu==1:
        C=list(range(1,Q))
        H=[(a&3)+4*int((a&3)==0 or (a>>2)==1) for a in C]
        audit(C+[1],1,Q)
    else:
        C=pspace(Q)+[1]*4
        H=[];count=0
        for a in C:
            if a&3:
                while a&3!=1:a=multiple(a)
                count+=1; H.append(1+4*(count if count<=3 else 0))
            else:H.append(4)
        audit(pspace(Q)+pspace(16),3,Q)
    audit(C,nu,Q);audit(H,nu,8 if nu==1 else 16)
    return len(C)
def primary(Q,nu,T):
    h=8 if nu==1 else 16
    G=[x for x in (range(1,Q*h) if nu==1 else pspace(Q*h)) if x>=h]
    g=len(G)
    L=g*T+1
    counts=[T]*g
    if nu==1:counts[0]+=1
    else:
        for a in pspace(16):counts[G.index(a*h)]+=1
        counts[0]-=2;counts[-1]-=2
    R=1
    while 8*R<=min(counts):R*=2
    extra=iter(range(R.bit_length()-1));labels=[];weights={}
    for x,t in zip(G,counts):
        j=next(extra,None) if not t%2 else None
        z=x+(Q*h<<j if j is not None else 0)
        # For nu=3 the added checks are single binary bits, applied only to X labels.
        labels.append((z,multiple(x) if nu==3 else 0,t))
    assert sum(t for _,_,t in labels)==L
    assert min(counts)>=3 and 2*(R+1)<min(counts)
    assert len(reduce_span([r for a,b,t in labels for r in (a,b)]))==(Q*h*R).bit_length()-1
    odds=[a for a,b,t in labels if t%2]
    if nu==3:
        for i in range((Q*h*R).bit_length()):
            r=0
            for a in odds:
                b=multiple(a)
                if (a>>i)&1:r^=b
                if (b>>i)&1:r^=a
            assert r==0
    for a,b,t in labels:
        for u in ([a,b,a^b] if nu==3 else [a]):weights[u%(Q*h)]=t
    assert set(weights)==set(range(h,h*Q))
    return dict(nu=nu,Q=Q,L=L,R=R,t=min(counts),labels=len(weights))
# Exact joint spanning test. Each family has the same unitaries with commuting signs.
def joint():
    p=1009
    # Orthogonal frames defined by 2 rational Cayley matrices, computed over F_p.
    import random
    rng=random.Random(101)
    def frame(n,cols):
        X=[[rng.randrange(31) for i in range(n)] for j in range(n)]
        A=[[int(i==j)+X[i][j]-X[j][i] for j in range(n)]+[int(i==j)-X[i][j]+X[j][i] for j in range(cols)] for i in range(n)]
        for i in range(n):
            a=next(j for j in range(i,n) if A[j][i]%p)
            A[a],A[i]=A[i],A[a]
            A[i]=[x*pow(A[i][i],-1,p)%p for x in A[i]]
            for j in range(n):
                if j!=i:A[j]=[(x-A[j][i]*y)%p for x,y in zip(A[j],A[i])]
        return [row[n:] for row in A]
    # Here r>=2k and t*k=M+r.
    M,r,k,t=64,16,5,16
    f=frame(r,2*k);g=frame(M-r,k)
    W=[z[k:] for z in f]+g;V=[z[:k] for z in f]
    def check(perm):
        A=[[(1 if (perm[a]&j).bit_count()%2==0 else -1)*row[i] for j in range(t) for i in range(k)] for a,row in enumerate(W+V)]
        assert rank(A,p)==M+r
    for _ in range(20):
        perms=[]
        for j in range(M//r):
            perm=list(range(t));rng.shuffle(perm);perms+=perm
        check(perms+perms[:r])
    return dict(M=M,small=r,k=k,rank=M+r,classes=20,prime=p)
tests=dict(x=x_check(),classical=[classical(2,2,3,1,{(0,)},1),classical(2,1,3,3,{(0,0,0),(1,1,1)},1),classical(3,1,1,1,{(0,)},0),classical(2,1,3,2,{(0,0),(1,0)},1)],aux=[(Q,nu,auxiliary(Q,nu)) for Q in [16,64,256,1024] for nu in [1,3]],primary=[primary(Q,nu,T) for T in (14,36) for Q in [16,64,256] for nu in [1,3]],joint=joint())
Path(__file__).with_suffix('.json').write_text(json.dumps(tests,indent=2)+'\n',encoding='utf8')
print(tests['classical'],tests['joint'])
