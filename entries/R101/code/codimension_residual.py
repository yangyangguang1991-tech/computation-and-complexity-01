"""First exact examples for the defect-one question. This small n=8
test only exercises the residual-projector criterion and all three
hyperplane cases. It does not settle the unrestricted conjecture."""
from itertools import combinations
from pathlib import Path
import json
def run():
    n=8
    m=4
    F=[0,15]
    A=16
    N=128
    modes=[(s,y) for y in F for s in range(8)]
    def sign(x):return 1-2*(x.bit_count()%2)
    def ket(a,y):
        return (a|((a^y)<<m))&127
    # A column at positive mode (s,y) is paired with (15-s,15-y)
    # in the negative half, so no column span contains a single basis word.
    def make(s,y):
        col=[0]*N
        for a in range(16):
            col[ket(a,y)]=sign(s&a)
            col[ket(a,y^15)]=sign((s^15)&a)
        return col
    W=[make(*t) for t in modes]
    assert max(sum(col[x]**2 for col in W) for x in range(N))==16
    # Complete orthogonality of all n*A error images in physical space.
    err=[0]+[1<<j for j in range(n-1)]
    images=[[w[x^a] for x in range(N)] for a in err for w in W]
    assert len(images)==N
    for i,row in enumerate(images):
        assert sum(x*x for x in row)==32
        for other in images[:i]:assert sum(x*y for x,y in zip(row,other))==0
    # Integer Fourier matrix. B[s][t]/(32*N) is the full projector.
    M=[[sum(sign(s&x)*w[x] for x in range(N)) for w in W] for s in range(N)]
    B=[[sum(x*y for x,y in zip(a,b)) for a in M] for b in M]
    H=[[n-2*(s^t).bit_count() for t in range(N)] for s in range(N)]
    for s in range(N):
        for t in range(N):assert H[s][t]*B[s][t]==32*N*int(s==t)
    cases=[]
    for J in [[0],[0,8],[0,1],[0,1,2],list(range(A))]:
        L=len(J)
        number=len({modes[j][0] for j in J})
        w=[sum(row[j] for j in J) for row in M]
        assert sum(x*x for x in w)==32*N*L
        # Rebuild P from hyperplane contrasts and all unaltered columns.
        # The contrasts may be taken to be a Helmert basis.
        C=[([r[i] for r in M],1)for i in range(A) if i not in J]
        for k in range(1,L):
            C.append(([sum(row[i] for i in J[:k])-k*row[J[k]] for row in M],k*(k+1)))
        assert len(C)==A-1
        mult=1
        from math import lcm
        for _,d in C:mult=lcm(mult,d)
        E=[]
        for s in range(N):
            es=[]
            for t in range(N):
                cp=sum(u[s]*u[t]*(mult//d) for u,d in C)
                er=32*N*mult*int(s==t)-H[s][t]*cp
                assert er*L==H[s][t]*w[s]*w[t]*mult
                es.append(er)
            E.append(es)
        # Detect phase consistency without using w. The entries are real,
        # so each nonzero edge determines a relative sign.
        vertices={s for s in range(N) if E[s][s]}
        assert all(E[s][s]>=0 for s in range(N))
        assert sum(E[s][s] for s in range(N))==32*N*mult*n
        for s in range(N):
            for t in range(N):
                assert n*n*E[s][t]**2==H[s][t]**2*E[s][s]*E[t][t]
        signs={}
        components=0
        for s in sorted(vertices):
            if s in signs:continue
            components+=1
            signs[s]=1
            stack=[s]
            while stack:
                a=stack.pop()
                for b in vertices:
                    if not H[a][b]:continue
                    z=signs[a]*(1 if E[a][b]*H[a][b]>0 else -1)
                    if b not in signs:
                        signs[b]=z
                        stack.append(b)
                    assert signs[b]==z
        cases.append(dict(J=J,distinct_modes=number,frequency_support=len(vertices),components=components))
    return dict(passed=True,n=n,physical_words=N,code_rank=A-1,extension_rank=A,
        largest_basis_overlap_numerator=16,denominator=32,cases=cases)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    result=run()
    print(result)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
