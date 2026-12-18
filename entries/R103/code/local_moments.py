"""Exact fourth moment checks by Pauli multiplication and graph contractions.
Standard library. No floating point or numerical eigensolvers.
"""
from itertools import combinations,permutations
from pathlib import Path
from random import Random
from collections import Counter
import json

I=range(3)
def tr(A):return [list(row) for row in zip(*A)]
def mm(A,B):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def dot(A,B):return sum(x*y for a,b in zip(A,B) for x,y in zip(a,b))
def norm(A):return dot(A,A)
def cof(A):
    def c(i,j):
        u,v=(i+1)%3,(i+2)%3
        r,s=(j+1)%3,(j+2)%3
        return A[u][r]*A[v][s]-A[u][s]*A[v][r]
    return [[c(i,j) for j in I] for i in I]
def pauli(site,label):
    b=0 if site==0 else 1<<(site-1)
    return (b if label in [0,1] else 0,b if label in [1,2] else 0)
def terms(E):
    c={}
    for (i,j),A in E.items():
        for a in I:
            for b in I:
                if A[a][b]:
                    x,z=pauli(i,a)
                    u,v=pauli(j,b)
                    assert (x|u,z|v) not in c
                    c[x|u,z|v]=A[a][b]
    return c
def pauli_square(E):
    T=terms(E)
    Q=Counter()
    Q[0,0]=sum(x*x for x in T.values())
    for (x,z),(u,v) in combinations(T,2):
        a,b=x^u,z^v
        j=((x&z).bit_count()+(u&v).bit_count()+2*(z&u).bit_count()-(a&b).bit_count())%4
        if j%2:continue
        Q[a,b]+=2*(1-j)*T[x,z]*T[u,v]
    return Q[0,0],sum(x*x for x in Q.values())
def check(n,E):
    W,H4=pauli_square(E)
    assert W==sum(map(norm,E.values())) and W>0
    w={e:norm(A) for e,A in E.items()}
    V=0
    a=0
    for e,A in E.items():
        v=norm(mm(A,tr(A)))
        assert w[e]**2-v==2*norm(cof(A))
        V+=v
        a+=norm(cof(A))
    B=E.copy()
    B.update({(j,i):tr(A) for (i,j),A in E.items()})
    lost=0
    cross=0
    for i,j in E:
        for k in range(n):
            if k==i or k==j:continue
            C=mm(B[i,k],B[k,j])
            loss=norm(B[i,k])*norm(B[k,j])-norm(C)
            assert loss>=0
            lost+=loss
            gain=-2*dot(cof(E[i,j]),C)
            cross+=gain
            left=w[i,j]*norm(B[i,k])-norm(mm(B[j,i],B[i,k]))
            right=w[i,j]*norm(B[j,k])-norm(mm(B[i,j],B[j,k]))
            assert 2*abs(gain)<=left+right
    assert cross<=lost
    cycles=0
    for i,j,k,l in combinations(range(n),4):
        for b,c,d in [(j,k,l),(j,l,k),(k,j,l)]:
            cycles+=dot(mm(B[i,b],B[b,c]),mm(B[i,d],B[d,c]))
    expanded=3*W**2-2*V+24*cycles-4*lost+4*cross
    assert expanded==H4,(n,H4,expanded)
    gap=(15*n*n-63*n+68)*W*W-n*(n-1)*H4
    assert gap>=0
    return gap,H4,lost,cross
def run():
    rng=Random(910317)
    summary=[]
    for n in range(4,10):
        edges=list(combinations(range(n),2))
        examples=[]
        for i in range(32):
            E={(u,v):[[rng.randint(-4,4) if (u or j==0) else 0 for l in I] for j in I] for u,v in edges}
            examples.append(check(n,E))
        z=sum(x[3]<0 for x in examples)
        y=sum(x[3]>0 for x in examples)
        assert min(z,y)>0
        # Integer rank-one extremizers. Each local vector has norm 3.
        vectors=[[3,0,0]]+[[1,2,-2] if x%2 else [-2,1,2] for x in range(n-1)]
        E={(u,v):[[a*b for b in vectors[v]] for a in vectors[u]] for u,v in edges}
        assert check(n,E)[0]==0
        # Compare to the explicit diagonal extremizer on all 2^(n-1) states.
        vals=[((n-2*x.bit_count())**2-n)//2 for x in range(1<<(n-1))]
        assert sum(vals)==0 and sum(v*v for v in vals)==len(vals)*len(edges)
        assert sum(v**4 for v in vals)*n*(n-1)==(15*n*n-63*n+68)*len(edges)**2*len(vals)
        summary.append(dict(qubits=n-1,dense=len(examples),gain_positive=y,gain_negative=z,
            min_strict_gap=min(x[0] for x in examples),extremal=True))
    return dict(passed=True,instances=summary)
if __name__=='__main__':
    if not __debug__:raise SystemExit('do not use -O')
    obj=run()
    print(obj)
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
