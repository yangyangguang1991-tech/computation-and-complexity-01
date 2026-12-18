"""Reconstruct the 762 directions over F_(2^21) in polynomial coordinates.
No auxiliary packages. Check every projective line and verify witnesses by
directly summing six independently generated columns. Assertions must be on."""
from array import array
from pathlib import Path
from itertools import combinations,product
from math import comb
from random import Random
from collections import Counter
from hashlib import sha256
import json
if not __debug__:raise RuntimeError('Run without -O')
M=21
N=1<<M
P=N+5
E=array('I',[0])*(N-1)
L=array('i',[-1])*N
x=1
for i in range(N-1):
    assert L[x]==-1
    E[i]=x; L[x]=i
    x<<=1
    if x>=N:x^=P
assert x==1
def mul(x,y):
    return E[(L[x]+L[y])%(N-1)] if x and y else 0
def sq(x):return mul(x,x)
def inv(x):
    assert x
    return E[-L[x]]
def cube(x):return mul(x,sq(x))
def fifth(x):return mul(x,sq(sq(x)))
def dot(V,W):
    z=0
    for a,b in zip(V,W):z^=mul(a,b)
    return z
def row(s):return tuple(map(int,s))
u,v,d,e,f,g=V=list(map(row,('110011','001111','001001','100010','011001','100110')))
gram=[[dot(a,b) for b in V] for a in V]
assert gram==[[int(j==i0) for j in range(6)] for i0 in (2,3,0,1,4,5)]
def val(A,w):return tuple(dot(b,w) for b in A)
I6=[tuple(int(i==j) for i in range(6)) for j in range(6)]
sub=[E[j*((N-1)//127)] for j in range(127)]
assert set(sub)=={t for t in sub if E[(128*L[t])%(N-1)]==t}
assert all(a^b in set(sub) for a,b in combinations(sub,2))
def sh(a,b):return (mul(2,a)^mul(4,b),mul(4,a)^mul(6,b))
def base(l,w):
    a,b,r,s=val((u,v,f,g),w)
    t,z=sh(a,b)
    return a,b,mul(inv(l),r^mul(sq(l),t)),mul(inv(l),s^mul(sq(l),z))
dirs=[base(l,w) for l in sub for w in I6]
W=list(combinations(range(4),2))
def line(a,b):
    p=[mul(a[i],b[j])^mul(a[j],b[i]) for i,j in W]
    z=next((x for x in p if x),0)
    assert z
    h=inv(z)
    return tuple(mul(x,h) for x in p)
total=0
digest=sha256()
for i,a in enumerate(dirs):
    lines=set()
    for b in dirs[i+1:]:
        k=line(a,b)
        assert k not in lines
        lines.add(k); total+=1
        digest.update(b''.join(x.to_bytes(3,'little') for x in k))
assert total==comb(762,2)
def col(l,j,t):
    a=tuple(mul(x,t) for x in dirs[6*sub.index(l)+j])
    return a+(mul(inv(l),cube(t)^(t if d[j] else 0)),mul(inv(l),fifth(t)^(t if e[j] else 0)))
def add(w):
    res=0
    for t in w:res^=t
    return res
def pack(x,y):return x^(y<<M)
def unpack(z):return z%(1<<M),z>>M
def D(a,b,x,y):
    return pack(x^mul(a,sq(x))^mul(sq(a),x)^mul(b,sq(y))^mul(sq(b),y),
                y^mul(a,sq(sq(x)))^mul(sq(sq(a)),x)^mul(b,sq(sq(y)))^mul(sq(sq(b)),y))
def elim(a,b):
    piv={}
    dep=[]
    def rr(w):
        z=0
        while w:
            j=w.bit_length()-1
            if j not in piv:break
            h,g0=piv[j]
            w^=h;z^=g0
        return w,z
    for i in range(2*M):
        y=1<<i; w,z=rr(D(a,b,*unpack(y)))
        if w:piv[w.bit_length()-1]=w,z^y
        else:dep.append(z^y)
    assert len(dep)<=3
    return rr,dep
def target_witness(T):
    a,b,c0,c1,z,w=T
    rr,dep=elim(a,b)
    p,q=sh(a,b)
    choices=0; used=0;first=None
    for l in sub:
        r=mul(l,c0)^mul(sq(l),p)
        s=mul(l,c1)^mul(sq(l),q)
        v1=mul(l,z)^cube(r)^cube(s)
        v2=mul(l,w)^fifth(r)^fifth(s)
        residue,xy=rr(pack(v1,v2))
        if residue:continue
        choices+=1
        x,y=unpack(xy)
        assert D(a,b,x,y)==pack(v1,v2)
        params=tuple(dot((x,y,a,b,r,s),colj) for colj in zip(*V))
        out=tuple(add(h) for h in zip(*(col(l,i,t) for i,t in enumerate(params))))
        assert out==T
        if all(params):
            used+=1
            if first==None:first=[l,*params]
    assert choices>0 and choices%2==1
    return len(dep),choices,used,first
rng=Random(971216)
A=Counter();B=Counter();C=Counter();examples={}
pairs=list(product([0,1,2,3],repeat=2))
pairs+=[(sub[i],sub[j]) for i in range(12) for j in range(12)]
pairs+=[(rng.randrange(N),rng.randrange(N)) for i in range(864)]
for a,b in pairs:
    T=(a,b,*(rng.randrange(N) for i in range(4)))
    k,m,h,cert=target_witness(T)
    A[k]+=1;B[m]+=1;C[h]+=1
    if cert and k not in examples:examples[k]=dict(goal=T,witness=cert)
assert sum(A.values())==1024
assert target_witness((0,)*6)[1:]==(127,0,None)
out=dict(modulus=P,field_size=N,primitive_order=N-1,gram=gram,nonzero_lambdas=len(sub),
         directions=len(dirs),pair_tests=total,triples_certified=comb(len(dirs),3),
         normalized_lines_sha256=digest.hexdigest(),target_tests=sum(A.values()),codimensions=dict(sorted(A.items())),
         parameter_counts_including_zeros=dict(sorted(B.items())),nonzero_word_counts_one_solution_per_parameter=dict(sorted(C.items())),
         certificates=examples,zero_target='127 formal solutions, each all zero. Actual zero uses the empty sum.')
print(total,comb(len(dirs),3),A,B,C)
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
