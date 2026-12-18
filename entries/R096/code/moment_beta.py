from parity_weak import *
from math import factorial
def norm(N,k,d=3):
    n=2*N;p=k-1;q=n-k;r=N-k
    prob=masses(N,d,k)
    scale=F(1,C(n,k)*k)
    z=prob[k-2]/(C(n,k-2)*(r+2)) if d==3 else F(1)
    prob={i:t/z for i,t in prob.items()}
    theta=prob[k]/C(n,k)
    hmass=[F(0)]*k
    for a,pa in prob.items():
        for b,pb in prob.items():
            if a==b==k:continue
            factor=pa*pb/C(n,b)
            for i in range(min(a,b)+1):
                h=(a+b)//2-i
                hmass[h]+=factor*(C(a,i)*C(n-a,b-i))
    v=[scale*y/(C(p,h)*C(q,h)) for h,y in enumerate(hmass)]
    dc=[]
    row=v[::-1]
    while row:
        dc.append(row[0])
        row=[y-x for x,y in zip(row,row[1:])]
    return theta,[-f*C(p,a) for a,f in enumerate(dc)]
def solve(M):
    p=len(M)
    for j in range(p):
        v=M[j][j]
        M[j]=[x/v for x in M[j]]
        for i in range(p):
            if i!=j:M[i]=[x-M[i][j]*y for x,y in zip(M[i],M[j])]
    return [row[-1] for row in M]
@lru_cache(None)
def be(a,h=1): # 1/4 B(a,h+1/2)
    assert a>=1
    if a==1:return F(1,4*h+2)
    return be(a-1,h)*F(2*(a-1),2*(a-1)+2*h+1)
def betaFit(N,k,h=1,offset=-1):
    th,s=norm(N,k)
    M=[[be(a+offset+i,h) for i in range(k-2)]+[s[a]] for a in range(2,k)]
    return solve(M)
if __name__=='__main__':
    for k in [8,9]:
        for r in range(4):
            th,s=norm(k+r,k)
            print('k',k,'r',r,'th',th, 'S', ' '.join(str(v) for v in s))
            print('betaRat', ' '.join(str(v/be(a-1)) for a,v in enumerate(s) if a>=2))
            print('betaFit', ' '.join(str(v) for v in betaFit(k+r,k)))
