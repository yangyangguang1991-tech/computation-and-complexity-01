"""Test conditional negativity on the (k-1)-slice."""
from fractions import Fraction as F
from math import comb
def C(v,a):
    return comb(v,a) if 0<=a<=v else 0
def kernel(N,k,mode):
    n=2*N
    p=k-1
    q=n-1-p
    ret=[F(0)]*(p+1)
    for a in range(k%2,k,2):
        for b in range(k%2 if mode!='cross' else k,k+1,2):
            for i in range(min(a,b)+1):
                h=(a+b)//2-i
                ret[h]+=C(n,a)*C(a,i)*C(n-a,b-i)
    tab=[F(y,C(p,h)*C(q,h)) for h,y in enumerate(ret)]
    row=tab[::-1];dc=[]
    while row:
        dc.append(row[0])
        row=[y-x for x,y in zip(row,row[1:])]
    return tab,dc
def calc(N,k):
    n=2*N
    p=k-1
    q=n-k
    rho=F(2**(n-2)-sum(C(n,a) for a in range(k%2,k,2)),C(n,k))
    x,a=kernel(N,k,'cross')
    y,b=kernel(N,k,'sq')
    val=[r+(2*rho-1)*s for r,s in zip(y,x)]
    cf=[r+(2*rho-1)*s for r,s in zip(b,a)]
    lam=[sum((-1)**i*C(l,i)*sum(C(p-l,j)*C(q-l,j)*val[i+j] for j in range(p-l+1)) for i in range(l+1)) for l in range(1,p+1)]
    return cf,lam
from math import prod,factorial as fac
def beta(a):
    return F(1,6)*prod(F(2*i,2*i+3) for i in range(1,a))
def coeff(N,k):
    p=k-1
    q=2*N-k
    scale=F(fac(p)*fac(q),fac(2*N))
    d,_=calc(N,k)
    M=[[beta(a+i) for i in range(p)]+[-d[a]*scale*C(p,a)] for a in range(1,p+1)]
    for j in range(p):
        v=M[j][j]
        M[j]=[x/v for x in M[j]]
        for i in range(p):
            if i!=j:M[i]=[x-M[i][j]*y for x,y in zip(M[i],M[j])]
    return [row[-1] for row in M]
if __name__=='__main__':
    for k in [7,8,11]:
        for r in range(0,6):
            print(k,r, ' '.join(str(v) for v in coeff(k+r,k)))
