"""A 53-check Pauli example realizing all 16 targets of a coset in five bits."""
from itertools import combinations
from math import comb
from random import Random
from pathlib import Path
import json
from hashlib import sha256
def lin(B,x):
    y=0
    while x:
        u=x&-x
        y^=B[u.bit_length()-1]
        x^=u
    return y
def inv(A):
    r=len(A); b={}
    for j,v in enumerate(A):
        w=1<<j
        while v:
            u=v&-v
            if u not in b:b[u]=v,w;break
            v^=b[u][0];w^=b[u][1]
    if len(b)<r:return
    R=[]
    for i in range(r):
        x=1<<i;y=0
        while x:
            t=x&-x
            x^=b[t][0];y^=b[t][1]
        R.append(y)
        assert lin(A,y)==1<<i
    return R
def residual(C,r):
    v=[0]*r
    for i in range(r):
        for a,b in C:
            if (a>>i)&1:v[i]^=b
            if (b>>i)&1:v[i]^=a
    return v
def make():
    C=[]
    for j in range(16):
        b=1<<(5+3*j)
        C.extend([[b,b*2],[b^(16+j),b*4]])
    rng=Random(9427001);r=53
    while True:
        A=[rng.getrandbits(r) for _ in range(r)]
        R=inv(A)
        if R:break
    P=residual([(lin(R,a),lin(R,b)) for a,b in C],r)
    T=[]
    for j,v in enumerate(P):
        t=rng.getrandbits(r-j)<<j
        for i in range(j):t|=(((v>>i)^(T[i]>>j))&1)<<i
        T.append(t)
    G=C+[[a,lin(A,t)] for a,t in zip(A,T)]
    assert not any(residual(G,r))
    return G
def run():
    C=make()
    L=[[0],[],[],[]]
    for x,z in C:
        for w in (3,2,1):
            L[w].extend(a^b for a in L[w-1] for b in (x,z,x^z))
    W=set().union(*L)
    assert len(W)==sum(comb(len(C),k)*3**k for k in range(4))
    face=sorted(a for a in L[1]+L[2] if a<32)
    assert face==list(range(16,32))
    sums={x^y for x in face for y in face}|set(face)
    assert sums==set(range(32))
    hh=sha256()
    for a in sorted(W):hh.update(a.to_bytes(8,'little'))
    result=dict(n=len(C),rank=53,logical=len(C)-53,up_to_three=len(W),sha256=hh.hexdigest(),face=face,columns=C)
    print({k:v for k,v in result.items() if k!='columns'})
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    run()
