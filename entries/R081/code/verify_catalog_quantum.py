"""Exact finite checks for the companion analytic papers. Standard library."""
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, isqrt, prod
from collections import Counter
import json

def cycles(pi):
    s=set(range(len(pi)))
    a=0
    while s:
        i=next(iter(s)); a+=1
        while i in s:
            s.remove(i); i=pi[i]
    return a

def moment(b,u,h,s):
    n=b*u*h
    numerator=sum(h**cycles(pi)*u**cycles(tuple((i+1)%s for i in pi))
                  for pi in permutations(range(s)))
    return F(numerator*b,prod(range(n,n+s)))

def compression():
    r=0
    for b,u,h in product(range(1,11),repeat=3):
        n=b*u*h
        if b*u==1:continue
        p=moment(b,u,h,2)
        z=moment(b,u,h,3)
        assert p==F(u+h,n+1)
        assert z==F(u*u+3*u*h+h*h+1,(n+1)*(n+2))
        assert 0<=z-p*p<=F(u*h+1,n*n)
        a=F(u*n-h,n*n-1)
        c=F(h*n-u,n*n-1)
        assert a+c==p and a/n+c==F(h,n)
        assert h*(p-F(h,n))<=F(h*u,n)
        assert F(u,2*n)<=a<=F(2*u,n)
        assert z-2*F(h,n)*p+F(h,n)**2<=F(3*(u**2+h*u),n*n)
        r+=1
    return r

def keyl():
    # Qubit Schur block for input diag(p,1-p). Evaluate all beta integrals
    # directly, by conditioning on the block and expanding a binomial.
    cases=0
    for t in range(1,19):
        for a in range(9):
            p=F(a,8)
            z=2*p-1
            mass=first=second=corr=F()
            for l in range(t//2+1):
                r=t-2*l
                w=(comb(t,l)-(comb(t,l-1) if l else 0))*(r+1)*(p*(1-p))**l
                f=(r+2 if r else 0)
                for j in range(r+1):
                    # x=|U_11|^2 has unweighted uniform law.
                    y=w*p**j*(1-p)**(r-j)/(r+1)
                    x=F(j+1,r+2)
                    xx=x*F(j+2,r+3)
                    mass+=y
                    first+=y*f*(2*x-1)
                    second+=y*f*f*(4*xx-4*x+1)
                    corr+=4*f*y*(x-xx)
            assert mass==1 and first==t*z
            assert second==t*(t-1)*z*z+t+corr
            cases+=1
    return cases

def star():
    checks=0
    for D in range(2,65):
        for k,q,e in product((1,2,3,4,5,8,13,21,34,55,64,100,257,4096),
                              range(1,D+2),(1,2,3,4,5,7,11,15,32,65)):
            if k*q<2:continue
            K=min(k*q*q,D*q*e,D*D)
            f=min(isqrt(k),e,max(1,D//q))
            u=min(D,q*f)
            b=min(k//(f*f),D//u)
            assert 2<=b*u<=D and K<=4*b*u*u<=4*K
            checks+=1
    return checks

def inverse():
    # Test the four scalar effects on a basis of Hermitian matrices.
    # Twice each projector is Gaussian integral. Every arithmetic result
    # is a small integer (real and imaginary parts have magnitude < 100).
    count=0
    for re,im in product(range(-4,5),repeat=2):
        weights=(re,-re,-im,im)
        sides=(1,-1,-1j,1j)
        assert sum(weights)==0
        assert sum(x*y for x,y in zip(weights,sides))==2*complex(re,im)
        assert sum(x*x*y for x,y in zip(weights,sides))==0
        assert sum(x*x for x in weights)==2*(re*re+im*im)
        count+=1
    return count

def cells():
    n=0
    for D in range(2,67):
        budgets=set()
        for k,q in product(range(1,D+2),repeat=2):
            if k*q==1:continue
            U=min(q,D);V=min(k*q,D)
            u=1<<(U.bit_length()-1)
            v=u*(1<<(min(k,D//u).bit_length()-1))
            assert 2<=v<=D and u<=U<2*u and v<=V<=4*v and v//u<=k
            budgets.add((u,v))
            n+=1
        assert sum(u for u,v in budgets)<=4*D
        assert sum(u*v for u,v in budgets)<=4*D*D
    values=[]
    for m in range(1,19):
        d=2**(2*m)
        dims=[(2**i,d//(2**i)) for i in range(m+1)]
        w=sum(min(a,c)*min(b,e) for a,b in dims for c,e in dims)
        assert w==d*(m+1)+2*sum((m+1-i)*(d>>i) for i in range(1,m+1))
        assert d*(m+1)<=w<=3*d*(m+1)
        values.append(w)
    return n,values

def seed():
    total=0
    for d in range(2,73):
        for u in range(1,d+1):
            for b in range(1,d//u+1):
                L=b*u*u
                r=d//(b*u)
                for R in range(1,d+1):
                    m=max(1,(d+R*L-1)//(R*L),(min(L* u,d)+u*R*R-1)//(u*R*R))
                    assert m*L<=2*d*d
                    assert R*m*L>=d and R*R*m*u>=min(L*u,d)
                    if r<u*u: assert L*u>d
                    total+=1
    return total

if __name__=='__main__':
    if not __debug__: raise SystemExit('Assertions required.')
    n,v=cells()
    print(json.dumps(dict(status='ok',haar_triples=compression(),qubit_keyl=keyl(),
        teleportation=star(),dual_signs=inverse(),cell_rounding=n,
        split_budgets_kernel=v,seed_rounding=seed()),indent=2))
