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
    for j in range(min(k,m),0,-1):
        p=mul(q[j],q[j])[::2]
        x=(r+j)**2
        u=series((h+[0]*(j+1-len(h)))[::-1],p[::-1],n)
        if verbose:
            print(j, ''.join('+' if a>0 else ('0' if a==0 else '-') for a in u), [round(float(a/x**max(0,i)/max(u[0],F(1,10**50))),4) for i,a in enumerate(u[:6])])
        if min(u)<0 and not verbose:return (k,m,r,j,next(i for i,t in enumerate(u) if t<0))
        A=F(at(h,x),at(p,x))
        tmp=sub(scale(p,A),h)
        h=[]
        for t in tmp[:0:-1]:
            h.append(t+(h[-1]*x if h else 0))
        if tmp:assert tmp[0]+x*h[-1]==0
        h=trim(h[::-1])
if __name__=='__main__':
    for m in range(1,16):
        neg=[]
        for r in range(0,min(m+2,7)):
            for k in range(max(1,m+1-r),m+7):
                case=test(k,m,r,40)
                if case:neg.append(case)
        print(m,len(neg),neg[:4])
    test(14,10,0,25,True)
    test(14,10,2,25,True)
