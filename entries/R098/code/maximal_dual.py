"""Alternative finite check. Compute the binary character averages directly.
Work backwards from a required number of close points using scaled integer
character sums, and enumerate the putative matching size. No imports from
the first checker. Degree profiles use combinations with replacement."""
from math import comb,gcd
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path
import json

def kernel(n):
    m=n//2
    w=[sum((-1)**j*comb(i,j)*comb(n-i,m-j) for j in range(m+1)) for i in range(0,m+1,2)]
    assert all(Q(s,w[0])==Q((-1)**i*comb(m,i),comb(n,2*i)) for i,s in enumerate(w))
    assert max(w[1:])==w[2] and min(w[1:])==w[1] and min(w[2:])==w[3]
    return w
def bounds(n,N):
    simple=[0]
    for i in range(2*N):simple.append(simple[-1]+i.bit_count())
    for j in range(2*N+1):
        assert all(simple[j]>=simple[i]+simple[j-i]+i for i in range(1,j//2+1))
    upper=[]
    cycle=[]
    for v in range(N+1):
        cap=max([0]+[2*v-g+upper[v-g] for g in range(1,v+1,2) if 2*g>=n])
        cycle.append(cap)
        upper.append(min(simple[2*v]//2,max(simple[v],cap)))
    return simple,upper,cycle
def profiles(u,v,e,t):
    # Generate both degree lists in increasing order independently.
    def gen(a,c):
        lo=max(1,e-(a-1)*c)
        hi=min(c,e-a+1)
        if hi<lo:return []
        def valid(d):
            if sum(d)!=e or (a>1 and d[-2]+d[-1]>c+2):return False
            if sum(comb(x,2) for x in d)>2*comb(c,2):return False
            return all(x*max(0,t-x-1)<=2*(a-1) for x in d)
        return [p for p in combinations_with_replacement(range(lo,hi+1),a) if valid(p)]
    X=gen(u,v)
    if not X:return 0
    Y=gen(v,u)
    for a in X:
        for b in Y:
            assert any(sum(x+y>=t for y in B)<x for A,B in ((a,b),(b,a)) for x in A)
    return len(X)*len(Y)
def eliminate(n):
    m=n//2
    # Use the original spectral bound, including the region B>n.
    N=n*(m-1)//4
    F,J,odd=bounds(n,N)
    C=kernel(n)
    z,low,pos,neg=C[:4]
    gain=2*neg-low-pos
    assert gain>0
    left=set()
    levels=0
    for v in range(1,N+1,2):
        for e in range(max(1,(v-m+1)*n//4),J[v]+1):
            h=m*(m-1-v)+2*e
            if h<0:continue
            if h>0 and z+(h-1)*low>2*e*pos:continue
            levels+=1
            # For any endpoint degree sum d, how many close disjoint
            # edges must occur for BOTH odd points of the edge?
            required=[]
            for d in range(2,min(e+1,n,v)+1):
                deficit=z+(2*d-3)*low+2*(e-d+1)*neg-h*pos
                R=max(0,-((-deficit)//gain))
                if R>e-d+1 or 2*R>3*(v-d)+(d-2):continue
                if 2*R>(e-d+1)+(d//2-1):continue
                required.append((d,R))
            if not required:continue
            for L in range(2,v//2+1):
                # The lower degree bound must be compatible with every
                # smaller matching. Test the smallest permissible d.
                best=next((d for d,R in required if R<=6*(L-1)),None)
                if best is None:continue
                if any(k*best>v+4*comb(k,2) for k in range(2,L+1)):continue
                left.add((v,e,best))
    parts=[]
    for v,e,t in sorted(left):
        assert odd[v]<e and all(F[i]+F[v-i]<e for i in range(1,v))
        choices=sum(profiles(a,v-a,e,t) for a in range(1,v//2+1))
        parts.append([v,e,t,choices])
    print(n,levels,parts,flush=True)
    return dict(n=n,B_limit=N,first=levels,degree_tests=parts)
def quadratic(n):
    # Coefficients reconstructed from three evaluations.
    def f(a):
        h=n*(n//2-2)//2
        return a*(a-1)-(n//2-3)*(2*a-n)-Q(2*((a-n+1)*(n-3)*(n-5)+15*(h-1-a)),n)
    p=f(0)
    q=(f(1)-f(-1))/2
    assert f(1)+f(-1)-2*p==2 and p-q*q/4==Q(n*n+12*n-137,4)>0
    return str(p-q*q/4)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    rows=[eliminate(n) for n in [16,32,64,128]]
    out=dict(passed=True,results=rows,minima=[quadratic(2**k) for k in range(3,20)])
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
