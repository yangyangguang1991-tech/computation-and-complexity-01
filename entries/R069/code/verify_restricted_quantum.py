"""Small exact reference checks. No numerical libraries required."""
import json
from fractions import Fraction as F
from itertools import product, combinations
from math import prod, comb
from collections import Counter


def frame():
    # Each of the two choices consists of four binary POVMs on a label qubit.
    # Hermitian coefficients in I,X,Y,Z. First effect = (I + signed axis)/2.
    # Full coefficient Gram of the four active probabilities.
    rows = [(1,1,0,0),(1,-1,0,0),(1,0,1,0),(1,0,0,1)]
    G = [[sum(r[i]*r[j] for r in rows) for j in range(4)] for i in range(4)]
    def det(m):
        return sum((-1)**i*a*det([r[:i]+r[i+1:] for r in m[1:]]) for i,a in enumerate(m[0])) if m else 1
    minors = [det([[4*G[i][j]-(i==j) for j in range(n)] for i in range(n)]) for n in range(1,5)]
    assert all(a>0 for a in minors)
    # Rounding and saturation arithmetic for the effective message dimensions.
    tested=0
    for d in range(2,49):
        for k,q in product(range(1,2*d+1),repeat=2):
            if k*q==1: continue
            Q=min(q,d)
            K=min(k*Q*Q,d*Q)
            u=Q//2 if k==1 else min(Q,d//2)
            L=(d+u-1)//u
            b=2 if k==1 else min(k,L)
            assert 2<=b<=L and d<=L*u<2*d
            assert (2*u<=q if k==1 else (u<=q and b<=k))
            assert K<=9*b*u*u and b*u*u<=2*K
            tested+=1
    return dict(gram=G,positive_minors=minors,dimension_checks=tested)


def pauli():
    counts=[]
    for n in range(1,6):
        w=tuple(product(range(4),repeat=n))
        total=Counter()
        for s in product((1,2,3),repeat=n):
            ps=[p for p in w if all(x==0 or x==y for x,y in zip(p,s))]
            assert len(ps)==2**n
            for p,q in product(ps,repeat=2):
                total[p,q]+=1
        T=3**n
        by_r=Counter()
        for (p,q),times in total.items():
            den=total[p,p]*total[q,q]
            h,rem=divmod(T*times,den)
            assert not rem and h==3**sum(x==y!=0 for x,y in zip(p,q))
            by_r[tuple(x^y for x,y in zip(p,q))]+=h*h
        assert len(by_r)==4**n
        for r,v in by_r.items():
            k=n-r.count(0)
            assert v==28**(n-k)*2**k
        assert sum(T//total[p,p] for p in w)==10**n
        assert sum((T//total[p,p])**2 for p in w)==28**n
        counts.append([n,len(total),sum(by_r.values())])
    return counts


def swap():
    # Real, rational, noncommuting, two classical labels and qubit blocks.
    A=((4,2,0,0),(2,2,0,0),(0,0,4,1),(0,0,1,2))
    B=((1,0,0,0),(0,4,0,0),(0,0,4,-1),(0,0,-1,3))
    sub=lambda a,b:tuple(tuple(x-y for x,y in zip(u,v)) for u,v in zip(a,b))
    D=sub(A,B)
    def dot(a,b):
        return sum(x*y for row,r in zip(a,b) for x,y in zip(row,r))
    mm=lambda a,b:tuple(tuple(sum(x*y for x,y in zip(row,c)) for c in zip(*b)) for row in a)
    assert mm(A,B)!=mm(B,A) and sum(A[i][i] for i in range(4))==sum(B[i][i] for i in range(4))==12
    for a in (A,B):
        assert all(a[i][i]>0 and a[i][i]*a[i+1][i+1]>a[i][i+1]**2 for i in (0,2))
    def kernel(x,l,j):
        for u,v in product(range(2),repeat=2):
            a,b=2*l+u,2*j+v
            if x[a]//2==x[b]//2:
                y=list(x)
                y[a],y[b]=y[b],y[a]
                yield tuple(y),1 if u==v else -1
    def density(x,y):
        return prod((A,B)[i%2][x[i]][y[i]] for i in range(len(x)))
    value=second=overlap=0
    for x in product(range(4),repeat=4):
        for y,a in kernel(x,0,1):
            value+=a*density(x,y)
            second+=a*sum(b*density(x,z) for z,b in kernel(y,0,1))
    for x in product(range(4),repeat=6):
        for y,a in kernel(x,0,1):
            overlap+=a*sum(b*density(x,z) for z,b in kernel(y,0,2))
    assert value==dot(D,D)*12**2
    expected=(dot(mm(D,D),A)+dot(mm(D,D),B))*12-2*dot(A,D)*dot(B,D)
    assert overlap==expected*12**2
    p=[sum(a[i][i] for i in (j,j+1)) for a in (A,B) for j in (0,2)]
    assert F(second,12**4)<=8*sum(F(t,12)**2 for t in p)
    return dict(mean=str(F(value,12**4)),same_pair=str(F(second,12**4)),shared_index=str(F(overlap,12**6)))


def convexity():
    # Coefficient of t^2 in Tr[((I+tU)^(-1)Diag(y))^4].
    checks=0
    for a,b,c,x,y in product(range(-2,3),repeat=5):
        u=((a,b),(b,c));l=(x,y)
        power=lambda i,j,r: (int(i==j),-u[i][j],sum(u[i][k]*u[k][j] for k in range(2)))[r]
        actual=0
        for ids in product(range(2),repeat=4):
            for powers in ((2,0,0,0),(0,2,0,0),(0,0,2,0),(0,0,0,2),
                           (1,1,0,0),(1,0,1,0),(1,0,0,1),(0,1,1,0),(0,1,0,1),(0,0,1,1)):
                actual+=prod(power(ids[j-1],ids[j],powers[j])*l[ids[j]] for j in range(4))
        formula=sum(2*u[i][j]**2*sum(l[i]**z*l[j]**(4-z) for z in range(5))
                    for i,j in product(range(2),repeat=2))
        assert actual==formula and formula>=0
        checks+=1
    return checks


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    print(json.dumps(dict(status='ok',frame=frame(),pauli=pauli(),swap=swap(),
                          convexity=convexity()),indent=2))
