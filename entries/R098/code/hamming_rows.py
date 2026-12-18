from fractions import Fraction as F
from math import comb
from itertools import combinations
from collections import Counter
def profiles(n):
    # Reduced echelon subspaces on n-1 coordinates.
    p=Counter()
    for t in range(1,n):
        for piv in combinations(range(n-1),t):
            free=[(i,j) for i,k in enumerate(piv) for j in range(k+1,n-1) if j not in piv]
            for mask in range(1<<len(free)):
                a=[1<<j for j in piv]
                for h,(i,j) in enumerate(free):
                    if mask>>h&1:a[i]+=1<<j
                w=[0]
                for x in a:w+=[x^y for y in w]
                b=[0]*(n//2+1)
                for x in w[1:]:
                    i=x.bit_count()
                    b[min(i,n-i)]+=1
                p[(t,*b[1:])]+=1
    return p
def K(n,i,j):
    return sum((-1)**a*comb(j,a)*comb(n-j,i-a) for a in range(i+1))
def check(M,a6,a8,p):
    n=8
    counts={0:M,4:M*(M-1)-2*a6-2*a8,6:2*a6,8:2*a8}
    Y=[sum(K(n,i,j)*a for j,a in counts.items()) for i in range(1,5)]
    y=[F(t,comb(n,i+1)) for i,t in enumerate(Y)]
    if min(y)<M%2:return False
    for s in [1,2,3]:
        cap=16>>s
        a,b=divmod(M,cap)
        if sum(F(comb(n-j,s),comb(n,s))*c for j,c in counts.items())>a*cap**2+b**2:return False
    for t,*w in p:
        v=M%(1<<t)
        if sum(x*z for x,z in zip(w,y))<v*((1<<t)-v):return False
    return True
if __name__=='__main__':
    p=profiles(8)
    print('weights',len(p),'subspaces',sum(p.values()))
    for m in [13,14,15,16]:
        for a8 in range(m//2+1):
            for a6 in range(1,2*(m-2*a8)+1):
                if check(m,a6,a8,p):print('pass',m,a6,a8)
