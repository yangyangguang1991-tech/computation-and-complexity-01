"""Finite exact checks of the pilot exchange and the tensor swap in R074."""
from fractions import Fraction as F
from itertools import product
from math import factorial,prod
import json

def ip(v,w):return sum(x*y for x,y in zip(v,w))

def outer(x,y):return [[v*w for w in y] for v in x]

def add(A,B):return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]

def scale(A,x):return [[x*v for v in row] for row in A]

def apply(A,y):return [ip(row,y) for row in A]

def mul(A,B):return [[ip(row,col) for col in zip(*B)] for row in A]

def eye(d):return [[int(i==j) for i in range(d)] for j in range(d)]

def inv(A):
    n=len(A)
    t=[list(map(F,a+b)) for a,b in zip(A,eye(n))]
    for i in range(n):
        assert t[i][i]>0
        t[i]=[x/t[i][i] for x in t[i]]
        for j in range(n):
            if i!=j:t[j]=[x-t[j][i]*y for x,y in zip(t[j],t[i])]
    return [r[n:] for r in t]

def laws(probs,b):
    for n in product(range(b+1),repeat=b):
        if sum(n)==b:
            p=factorial(b)*prod(x**k/factorial(k) for x,k in zip(probs,n))
            if p:yield n,p

def check_exchange():
    tables=shifts=identities=0
    for b in (2,3,4):
        a=[(1,0),(0,1),(1,-2),(0,0)][:b]+[(1,1),(1,-1),(2,1),(0,0)][:b]
        grids=[tuple(F(j+1,(b*(b+1))//2) for j in range(b)),
               tuple(F(int(j==0)) for j in range(b)),tuple(F(1,b) for _ in range(b))]
        memo={}
        def info(count):
            if count in memo:return memo[count]
            w=[F(1,1+y) for y in count]
            G=scale(eye(2),0)
            for u,x in zip(w,a):G=add(G,scale(outer(x,x),u))
            H=inv(G)
            B=[[v*u for v in apply(H,x)] for u,x in zip(w,a)]
            memo[count]=w,H,B
            return w,H,B
        for p0,p1 in product(grids,repeat=2):
            p=p0+p1
            left=[scale(eye(2),0) for _ in a]
            right=[scale(eye(2),0) for _ in a]
            for (c,u),(d,v) in product(laws(p0,b),laws(p1,b)):
                count=c+d
                tables+=1
                w,H,B=info(count)
                R=[[ip(x,apply(H,y)) for y in a] for x in a]
                for s in range(2*b):
                    assert sum(w[i]*R[s][i]**2 for i in range(2*b))==R[s][s]
                for i in range(2*b):
                    left[i]=add(left[i],scale(outer(B[i],B[i]),u*v*p[i]))
                    if not count[i]:continue
                    for j in range(b*(i//b),b*(i//b+1)):
                        new=list(count)
                        new[i]-=1
                        new[j]+=1
                        W,J,V=info(tuple(new))
                        assert abs(ip(a[i],apply(J,a[j])))<=2*abs(R[i][j])
                        shifts+=1
                        right[i]=add(right[i],scale(outer(V[i],V[i]),u*v*count[i]*p[j]/b))
            assert left==right
            identities+=len(a)*4
    return dict(tables=tables,one_count_shifts=shifts,scalar_identities=identities)

def tensor(A,B):
    return [[a*b for a in row1 for b in row2] for row1 in A for row2 in B]

def test_swap():
    # The three two-level factors are prefix, intermediate and suffix.
    # The products have exact Gaussian integer entries, magnitude below 2^24.
    pauli=[eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]
    base=[tensor(a,b) for a,b in product(pauli,repeat=2)]
    swap=[[int((i//2,i%2)==(j%2,j//2)) for j in range(4)] for i in range(4)]
    cases=0
    def trace(A):return sum(A[i][i] for i in range(len(A)))
    for it in range(6):
        B=scale(eye(4),0);C=scale(eye(2),0)
        for i,X in enumerate(base):B=add(B,scale(X,(i*i+5*i*it+it)%11-5))
        for j,X in enumerate(pauli):C=add(C,scale(X,(it+3*j)%7-3))
        M=[[sum(C[k][l]*B[2*l+i][2*k+j] for k,l in product(range(2),repeat=2)) for j in range(2)] for i in range(2)]
        body=scale(eye(8),0)
        for x,y,z in product(pauli,repeat=3):
            v=trace(mul(B,tensor(x,y)))*trace(mul(C,x))
            body=add(body,scale(tensor(y,tensor(z,z)),v))
        assert body==scale(tensor(M,swap),8)
        assert mul(body,body)==scale(tensor(mul(M,M),eye(4)),64)
        cases+=128
    return cases

if __name__=='__main__':
    if not __debug__:raise SystemExit("Do not disable assertions")
    print(json.dumps(dict(status='ok',**check_exchange(),swap_entries=test_swap()),indent=2))
