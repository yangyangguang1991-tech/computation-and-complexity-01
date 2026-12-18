import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from parity_weak import *
def run(N,d):
    m=N-d
    vv=[[F(t**max(j-m-1,0)*prod(t-i+1+2*a for a in range(i))) for t in range(j+1)] for j in range(N+1) for i in [min(j,m+1)]]
    rest=[F(1)]*(N+1)
    E=[]
    old=F(0)
    for j in range(N,0,-1):
        P=vv[j]
        a=rest[j]/P[j]**2
        old=a-old
        E.append(old)
        rest=[(rest[t]-a*P[t]**2)/(j*j-t*t) for t in range(j)]
    E=[F(0)]+E[::-1]
    assert rest==[E[1]]
    c=[F(0)]+[F(j*(j-1),2) if j<=m+1 else F(0) for j in range(1,N+1)]
    for r in range(N):
        k=N-r
        h=[(r+j)**2-2*c[j] for j in range(k+1)]
        w=[x*y for x,y in zip(E,h)]
        assert sum((-1)**j*y for j,y in enumerate(w))==0 or k==1
        yield r,E,c,h,w
        nxt=[F(0)]
        Y=0
        for j in range(1,k+1):
            Y=w[j]-Y
            nxt.append(Y)
        assert Y==0 or k==1
        E=[nxt[j]+E[j+1]*(c[j+1]/(r+j+1))**2 for j in range(k)]
        b=[F(0)]
        for j in range(1,k):
            b.append(F((r+j+1)**2,(r+j)**2)*c[j]*((r+j)**2-b[j-1])/((r+j+1)**2-c[j+1]))
        c=b
if __name__=='__main__':
 for N,d in [(10,5),(13,6),(14,11),(20,18)]:
    print(N,d)
    for r,E,c,h,w in run(N,d):
        print(r, [round(float(y/max(w)),3) for y in w[1:]])
