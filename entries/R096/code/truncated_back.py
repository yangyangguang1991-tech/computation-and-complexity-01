"""Power coefficients of H_j(1/u)/P_j(1/u) and scaled weights."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from truncated_probe import *
def series(p,q,n):
    assert q[0]==1
    out=[]
    for i in range(n):
        u=p[i] if i<len(p) else 0
        out.append(u-sum(a*b for a,b in zip(q[1:],out[::-1])))
    return out
def test(k,m,r,n,verbose=False):
    q=row0(m)
    for i in range(r):
        q=nextrow(q,i)
    h=hermite(m,r,k-m) if k>=m else [F(1)]
    A1=E1=None
    for j in range(min(k,m),0,-1):
        p=mul(q[j],q[j])[::2]
        x=(r+j)**2
        u=series((h+[0]*(j+1-len(h)))[::-1],p[::-1],n)
        A=F(at(h,x),at(p,x))
        tmp=sub(scale(p,A),h)
        h=[]
        for t in tmp[:0:-1]:
            h.append(t+(h[-1]*x if h else 0))
        if tmp:assert tmp[0]+x*h[-1]==0
        h=trim(h[::-1])
        c=lambda i:(q[i-1][-3] if i>2 else 0)-(q[i][-3] if i>1 else 0)
        d=lambda i: (r+i)**2-c(i)
        e=h[-1] if len(h)==j else F(0)
        E0=e*d(j)**2/x
        E1=E1 or 0
        aa=E0+E1
        if verbose:print(j, 'c/x',round(float(c(j)/x),4),'alpha',float(A),'E/alpha',round(float(e/A),4),'ratio',round(float(aa/A1*(d(j+1)/c(j+1))**2),4) if A1 else 0, 'alphaRel',round(float(aa/A1),3) if A1 else 0)
        if A1 and aa*d(j+1)**2<A1*c(j+1)**2 and not verbose:return (k,m,r,j,float(aa/A1*(d(j+1)/c(j+1))**2))
        E1=e*c(j)**2/x
        A1=aa
if __name__=='__main__':
    test(16,13,0,0,True)
    test(16,13,3,0,True)
    test(16,13,13,0,True)
    for m in range(1,17):
        neg=[]
        for r in range(0,min(m+2,7)):
            for k in range(max(1,m+1-r),m+5):
                case=test(k,m,r,0)
                if case:neg.append(case)
        print(m,len(neg),neg[:4])
