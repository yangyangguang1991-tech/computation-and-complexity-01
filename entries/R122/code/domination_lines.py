"""Checks of the projective line theorem and of the CWS lifting. No imports from other checkers."""
from itertools import product,combinations_with_replacement
from pathlib import Path
from collections import Counter
import json
if not __debug__:raise RuntimeError('Enable assertions')
def quad(a,b):
    return sum((((b if (a>>j)&1 else 0)^(a if (b>>j)&1 else 0)))<<(24*j) for j in range(max(a,b).bit_length()))
def commute(S):
    tot=0
    for x,y in S:tot^=quad(x,y)
    return tot==0
def covered(S):
    return {a for x,y in S for a in (x,y,x^y)}
def check_small(r):
    lines=[(i,j) for i in range(1,1<<r) for j in range(i+1,1<<r) if j<i^j]
    L=((1<<r)+1)//3
    tested=0;good=0
    for n in (L,L+1):
        count=0
        # A complete traversal of unordered multisets, including all repeated lines.
        for a in combinations_with_replacement(range(len(lines)),n):
            tested+=1
            mask=0;u=0
            for i in a:mask|=masks[i];u^=forms[i]
            if not u and mask==(1<<(1<<r))-2:count+=1
        assert bool(count)==(n==L)
        good+=count
    return r,tested,good
def mul2(a,k):
    # Fixed-point-free invertible linear map: block diagonal on 2 or 3 bits.
    if k==3:return ((a<<1)&7)^(3 if a&4 else 0)
    return [0,2,3,1][a%4]+(4*mul2(a>>2,k-2) if k>2 else 0)
def minlines(r):
    if r==2:return [(1,2)]
    if r==3:return [(1,2),(1,4),(1,6)]
    return minlines(r-2)+[((1<<(r-2))^a,(1<<(r-1))^mul2(a,r-2)) for a in range(1<<(r-2))]
def verify(r):
    S=minlines(r)
    assert len(S)==((1<<r)+1)//3
    for extra in ([],[(1,2)]*2,[(1,2),(1,4),(1,6)]):
        T=S+extra
        assert commute(T) and covered(T)==set(range(1,1<<r))
    return len(S)
def om(a):
    return [0,2,3,1][a&3]^(4*om(a>>2) if a>=4 else 0)
def dirs(j):
    return [v for v in range(1,4**j) if min(v,om(v),v^om(v))==v]
def cws_test(j,d):
    Q=4**j
    D=[0]+[b<<(2*i) for b in (1,2,3) for i in range(d)]
    cols=[u+Q*(a+4*w) for u in dirs(j) for a in range(4) for w in D]
    A=[(v,om(v)) for v in cols]
    B=[(1+4*u,om(1+4*u)) for u in dirs(j)]*2
    assert commute(A) and commute(B)
    Y=covered(A);Z=covered(B)
    assert Y=={p+Q*(a+4*w) for p in range(1,Q) for a in range(4) for w in D}
    assert {z%4 for z in Z}=={1,2,3} and {z//4 for z in Z}==set(range(1,Q))
    assert len(A)==len(covered(A))//3
    assert all(z%4 and z//4 for z in Z)
    # Tiny case, C={0}, d=1. Iterate all joint labels explicitly.
    stats={}
    if (j,d)==(2,1):
        M=Q*4*4**d
        total=M*(4*Q)
        X={Q*(a+4*w)+M*b for a in range(4) for w in range(4) for b in range(4*Q) if (b%4==a if w==0 else b//4==0)}
        hits=set(X)
        for v in Y|{z*M for z in Z}:
            new={u^v for u in X}
            assert not new&X
            hits|=new
        assert hits==set(range(total))
        stats=dict(centres=len(X),full=len(hits))
    return dict(j=j,d=d,lenA=len(A),lenB=len(B),**stats)
small=[]
for r in (3,4):
 lines=[(i,j) for i in range(1,1<<r) for j in range(i+1,1<<r) if j<i^j]
 masks=[(1<<i)|(1<<j)|(1<<(i^j)) for i,j in lines]
 forms=[quad(i,j) for i,j in lines]
 small.append(check_small(r))
res=dict(small=small,recursive={r:verify(r) for r in range(3,15)},cws=[cws_test(j,d) for j in (2,3,4) for d in (1,3,5)])
Path(__file__).with_suffix('.json').write_text(json.dumps(res,indent=2)+'\n',encoding='utf8')
print(res['small'],res['recursive'],res['cws'][0])
