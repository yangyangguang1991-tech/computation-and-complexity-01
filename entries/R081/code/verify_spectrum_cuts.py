"""Exact regression tests for the heterogeneous cut theorem.
These finite tests are supplementary. The analytic proof is in the cut bound.
Run with Python 3.10 or later, with assertions enabled.
"""
from fractions import Fraction as Q
from itertools import product, combinations_with_replacement
from math import comb, prod
from functools import cache
import json
if not __debug__: raise RuntimeError('Run without -O')

def tr(a):return tuple(zip(*a))
def add(a,b,s=1):
    return tuple(tuple(x+s*y for x,y in zip(l,r)) for l,r in zip(a,b))
def mul(a,b):
    return tuple(tuple(sum(x*y for x,y in zip(l,r)) for r in tr(b)) for l in a)
def inv(a):
    (w,x),(y,z)=a
    D=w*z-x*y
    assert D>0
    return tuple(tuple(Q(v,D) for v in r) for r in ((z,-x),(-y,w)))
I=((1,0),(0,1))
def quad(a,g):return mul(mul(tr(a),g),a)
def balance():
    n=0
    tests=[((2,1),(1,1)),((7,2),(2,1)),((3,-1),(-1,1)),((3,0),(0,1)),((5,0),(0,5)),((0,0),(0,0))]
    for G,J in product(tests,repeat=2):
        A=add(G,I,2)
        B=add(J,I,2)
        L=mul(inv(add(A,B)),A)
        K=inv(add(inv(A),inv(B)))
        assert K==add(quad(add(I,L,-1),A),quad(L,B))
        assert K==add(A,mul(A,L),-1)
        n+=int(mul(G,J)!=mul(J,G))
    return len(tests)**2,n

@cache
def moment(k):
    return 0 if k%2 else prod(range(1,k,2))
@cache
def expected(a,b,c,d,p,q,y):
    # E[(x1+y z1)^a (x2+y z2)^b x1^(c+p) x2^(d+q)].
    if min(a,b,c,d)<0:return Q(0)
    def component(s,t):
        return sum(comb(s,j)*y**j*moment(j)*moment(s-j+t) for j in range(s+1))
    return component(a,c+p)*component(b,d+q)

def gaussian():
    A=((4,1),(1,3))
    B=((9,2),(2,3))
    L=mul(inv(add(A,B)),A)
    assert L!=tr(L)
    R=add(I,L,-1)+add(((0,0),(0,0)),L,-1)
    RR=mul(R,tr(R))
    RL=mul(R,tr(L))
    LL=mul(L,tr(L))
    count=0
    for y in (Q(0),Q(1,5),Q(1,2)):
        for deg in range(9):
            for variables in combinations_with_replacement(range(4),deg):
                alpha=[variables.count(i) for i in range(4)]
                def avg(der=(),mult=()):
                    a=alpha.copy()
                    coeff=1
                    for j in der:
                        coeff*=a[j]
                        a[j]-=1
                    return coeff*expected(*a,mult.count(0),mult.count(1),y)
                # Compare the raw channel Hessian with the expression
                # obtained by transferring common shifts to the prior.
                lhs=sum(avg((i,i)) for i in range(2))
                rhs=sum(RR[i][j]*avg((i,j)) for i,j in product(range(4),repeat=2))
                rhs+=2*sum(RL[i][j]*avg((i,),(j,)) for i,j in product(range(4),range(2)))
                rhs+=sum(LL[i][j]*(avg((),(i,j))-(i==j)*avg()) for i,j in product(range(2),repeat=2))
                assert lhs==rhs,(alpha,y,lhs,rhs)
                count+=1
    return count

def pairs(a,b):
    return sum(n*m*min(u,v)*min(x,y) for n,u,x in a for m,v,y in b)
def cut(a,b,s,t):
    def part(a,s,flag):
        return [x for j,x in enumerate(a) if ((s>>j)&1)==flag]
    a0=part(a,s,1)
    b0=part(b,t,1)
    return pairs(a0,a0)+pairs(b0,b0)+pairs(part(a,s,0),part(b,t,0))
def examples():
    for t in range(2,102):
        D=t**20
        T=D**8
        a=[(t**29*D**2,1,D),(t**31*D**2,t**10,t**10)]
        b=[(t**33*D**2,1,D)]
        assert Q(pairs(a,a),T)==t**2+Q(1,t**2)+Q(2,t**10)
        assert Q(pairs(b,b),T)==t**6
        assert Q(pairs(a,b),T)==t**2+Q(1,t**6)
        assert Q(cut(a,b,1,0),T)==Q(1,t**2)+Q(1,t**6)
        assert cut(a,b,1,0)==min(cut(a,b,s,r) for s,r in product(range(4),range(2)))
    return 100
def bounded_types():
    types=list(product((1,2,7),((1,2),(1,8),(2,2),(2,8),(4,4))))
    ts=[(n,u,v) for n,(u,v) in types]
    groups=[a for a in combinations_with_replacement(ts,2) if a[0][1:]!=a[1][1:]]
    count=0
    for a,b in product(groups,repeat=2):
        def cost(x):return x[0]**2*x[1]*x[2]
        h=max(min(cost(x),cost(y),pairs([x],[y])) for x,y in product(a,b))
        def marked(g):return sum(1<<i for i,x in enumerate(g) if cost(x)<=h)
        val=cut(a,b,marked(a),marked(b))
        best=min(cut(a,b,i,j) for i,j in product(range(4),repeat=2))
        assert h<=best<=val<=3*4*h
        count+=1
    return count
if __name__=='__main__':
    a,b=balance()
    print(json.dumps(dict(matrix_pairs=a,noncommuting_pairs=b,
        gaussian_monomials=gaussian(),counterexample_parameters=examples(),
        two_type_instances=bounded_types(),cuts_per_instance=16),indent=2))
