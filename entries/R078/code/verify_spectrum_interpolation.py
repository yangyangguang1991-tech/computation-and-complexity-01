"""Independent finite tests for the interpolation identities. No third-party modules."""
import json
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
from math import factorial, prod

def weights(nodes):
    # Solve the interpolation system by coefficient extraction in the numerators.
    ans=[]
    for x in nodes:
        const,linear=Q(1),Q(0)
        for y in nodes:
            if y!=x:
                const,linear=(-y*const)/(x-y),(const-y*linear)/(x-y)
        ans.append(linear)
    return ans

def grid_tests():
    ntests=0
    for r in (1,2,3,4,5,6,8,16,32,64,128):
        sx=list(map(Q,[0,2,3]+[k*k for k in range(1,r+1)]))
        ty=[Q(0),Q(1,2),Q(-1,2),Q(1,3),Q(-1,3)]
        ty+=list(map(Q,[i*j for i in range(1,r+1) for j in (-1,1)]))
        c,d=weights(sx),weights(ty)
        for nodes,coeff in [(sx,c),(ty,d)]:
            powers=list(coeff)
            for k in range(len(nodes)):
                assert sum(powers)==int(k==1)
                powers=[u*x for u,x in zip(powers,nodes)]
                ntests+=1
            assert sum(abs(w)*(1+x*x) for w,x in zip(coeff,nodes))<1000
        for j in range(1,r+1):
            z=Q(2*factorial(r)**2,factorial(r-j)*factorial(r+j))
            assert abs(c[sx.index(j*j)])==z*6/(j*j*abs(2-j*j)*abs(3-j*j))
            assert abs(d[ty.index(j)])==z/(2*j*abs(1-4*j*j)*abs(1-9*j*j))
        if r<=6:
            # J(x,y) has both a linear part and the extra quadratic for positivity.
            for t in range(1,r+1):
                got=sum(u*v*(5+2*x-3*y+11*y*y)**t
                        for x,u in zip(sx,c) for y,v in zip(ty,d))
                assert got==(-6*t*(t-1)*5**(t-2) if t>=2 else 0)
                ntests+=1
    return ntests

# Each entry of a sparse Hermitian matrix is a sum of i^k. Repeated triples
# represent separate summands. Counts and real/imaginary parts are integers.
def multiply(A,B):
    return tuple((i,l,(k+h)%4) for i,j,k in A for p,l,h in B if j==p)

def trace(A):
    return sum(1 if k==0 else -1 if k==2 else 0 for i,j,k in A if i==j),sum(1 if k==1 else -1 if k==3 else 0 for i,j,k in A if i==j)

def add(a,b):
    return (a[0]+b[0],a[1]+b[1])

def times(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])

def gaussian_tests():
    # Direct expansion in the entries of g, integrating ordinary monomials.
    # Includes a complex off-diagonal generator and noncommuting matrices.
    D=3
    hs=(((0,0,0),(1,1,2)),((1,1,0),(2,2,2)),((0,1,0),(1,0,0)),
        ((1,2,3),(2,1,1)),((0,2,0),(2,0,0)),((0,2,3),(2,0,1)))
    assert all(trace(a)==(0,0) for a in hs)
    @lru_cache(None)
    def integral(args):
        counts=[0,0,0,0]
        for term in product(*args):
            a,b=[0]*D,[0]*D
            phase=0
            for i,j,k in term:
                a[i]+=1
                b[j]+=1
                phase+=k
            if a==b:
                counts[phase%4]+=prod(map(factorial,a))
        return counts[0]-counts[2],counts[1]-counts[3]
    checks=nonzero=0
    for r in range(1,7):
        for indices in combinations_with_replacement(range(len(hs)),r):
            H=tuple(hs[i] for i in indices)
            lhs=times((r,0),integral(H))
            rhs=0,0
            for i,j in permutations(range(r),2):
                M=multiply(H[j],H[i])
                others=tuple(H[l] for l in range(r) if l not in (i,j))
                rhs=add(rhs,times(trace(M),integral(others)))
                for k in range(r):
                    if k in (i,j):continue
                    W=multiply(H[k],M)
                    rest=tuple(H[l] for l in range(r) if l not in (i,j,k))
                    rhs=add(rhs,integral((W,)+rest))
            assert lhs==rhs and not lhs[1],(indices,lhs,rhs)
            checks+=1
            nonzero+=int(lhs!=(0,0))
    return dict(tests=checks,nonzero=nonzero)

def verify():
    if not __debug__:raise RuntimeError("Do not disable assertions")
    return dict(status='ok',grid_tests=grid_tests(),gaussian=gaussian_tests())
if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
