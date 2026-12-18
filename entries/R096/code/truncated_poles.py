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
        if r==0:
            tab=[]
            for a in range(1-j,j,2):
                if a<0:continue
                x0=a*a
                z=mul(*([[]]*2))
                rp=[F(1)]
                for aa in range(1-j,j,2):
                    if aa*aa!=x0:rp=mul(rp,[-aa*aa,1])
                diff=lambda p:at([i*v for i,v in enumerate(p)][1:],x0)
                t=F(at(h,x0),at(rp,x0))
                l=(diff(h)-t*diff(rp))/at(rp,x0) if a else t
                tab.append([float(t),float(l)])
            print(j, [[round(i*1e8,5) for i in row] for row in tab])
        A=F(at(h,x),at(p,x))
        tmp=sub(scale(p,A),h)
        h=[]
        for t in tmp[:0:-1]:
            h.append(t+(h[-1]*x if h else 0))
        if tmp:assert tmp[0]+x*h[-1]==0
        h=trim(h[::-1])
if __name__=='__main__':
    test(13,10,0,10,True)
