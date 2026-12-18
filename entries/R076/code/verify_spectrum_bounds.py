"""Finite rational checks for the channel and antichain proofs in spectrum."""
from fractions import Fraction as Q
from math import comb, factorial, prod
from itertools import product
import json
if not __debug__:raise RuntimeError("Enable assertions.")

# Complex numbers represented by rational pairs; multiplication by i^k.
def phase(k):
    return ((1,0),(0,1),(-1,0),(0,-1))[k%4]
def coefficients():
    tested=0
    # (x+i y)^a(x-i y)^b under x=(u+v)/2, y=(u-v)/(2i).
    for deg in range(17):
        for a in range(deg+1):
            b=deg-a
            z=[Q(0)]*(deg+1)
            for k in range(a+1):
                for l in range(b+1):
                    h=k+l
                    # i^k (-i)^l i^(-h) is real.
                    u,v=phase(k-l-h)
                    assert v==0
                    c=Q(comb(a,k)*comb(b,l)*u,2**deg)
                    for t in range(deg+1):
                        z[t]+=c*sum(comb(h,j)*comb(deg-h,t-j)*(-1)**(h-j) for j in range(max(0,t-deg+h),min(t,h)+1))
            assert all(val==int(t==a) for t,val in enumerate(z))
            tested+=len(z)
    return tested

def cosine_grid():
    tested=0
    # Work in the monomial basis, using only algebraic moments at Chebyshev nodes.
    for r in range(1,9):
        M=4*r+1
        polys=[[1],[0,1]]
        while len(polys)<=M:
            c=[0]+[2*x for x in polys[-1]]
            for k,x in enumerate(polys[-2]):c[k]-=x
            polys.append(c)
        f=polys[M]
        # Newton sums of the M roots of T_M, including repeated powers.
        sums=[Q(M)]
        for k in range(1,2*M):
            x=sum(f[M-j]*sums[k-j] for j in range(1,min(k-1,M)+1))
            if k<=M:x+=k*f[M-k]
            sums.append(-Q(x,f[M]))
        for i,j in product(range(M),repeat=2):
            val=sum(x*y*sums[a+b] for a,x in enumerate(polys[i]) if x for b,y in enumerate(polys[j]) if y)/M
            assert val==(0 if i!=j else 1 if i==0 else Q(1,2))
            tested+=1
    return tested

def antichains():
    cnt=0
    for d in range(1,27):
        D=2**d
        for g in range(1,7):
            delta=2**g
            for r in range(1,2+d//(2*g)):
                for m in (8,23):
                    for n in (r*m+1,r*m*D,r*m*D+1,3*r*m*D,*(2**k*m for k in range(0,d+4))):
                        if n<=r*m:continue
                        x=Q(r*m*D,n)
                        L=1
                        while L<r and delta**L<x:L+=1
                        l=1
                        while l<r and delta**l<=x:l+=1
                        assert l in (L,L+1)
                        cross=sum(Q(m*m*D,delta**abs(i-j)) for i,j in product(range(r),repeat=2) if i!=j and (i-j)%L==0)
                        assert cross*L<=4*L*n*m
                        p=r//l
                        a,b=n//p,m*l
                        K=D//delta**(l-1)
                        assert a>=b
                        score=p*min(a*a,b*b*K,a*b)
                        benchmark=min(n*n,r*m*m*D,n*m*l)
                        assert 4*score>=benchmark
                        cnt+=1
    return cnt

def menus():
    # At the six-setting example, sums of inverse radii and products
    # determine every moment of orders 0..3 on each ray.
    def moment(h,a,b):
        disc=4*b-3*a*a
        assert 0<disc<a*a
        return [b,a,1,0][h]
    rays=[((1,Q(1,2)),-1,1,Q(81,100)),((Q(1,2),1),-1,1,Q(81,100)),
          ((1,1),Q(5,4),Q(6,5),Q(9,10)*Q(6,5)**2)]
    n=0
    for k in range(4):
        for i in range(k+1):
            result=sum(w*moment(k,a,b)*x**i*y**(k-i) for (x,y),w,a,b in rays)
            assert result==Q(int((i,k)==(1,2)),4)
            n+=1
    return n

if __name__=='__main__':
    print(json.dumps(dict(coefficient_entries=coefficients(),cosine_orthogonality=cosine_grid(),
        antichain_parameters=antichains(),two_mode_moments=menus()),indent=2))
