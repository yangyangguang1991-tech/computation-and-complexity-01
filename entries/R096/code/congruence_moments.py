"""Independent numerical checks on a finite grid, not part of the sign proof.
Reconstruct the monic rows from their terminal conditions. Average pairs
of subsets by cardinality and exact intersection instead of endpoint bounds."""
from pathlib import Path
from math import prod
from functools import lru_cache
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from parity_weak import masses,value,F,C

@lru_cache(None)
def stats(N,d,k):
    n=2*N
    probabilities=masses(N,d,k)
    assert min(probabilities.values())>=0 and probabilities[k]>0
    u=sum(j*p for j,p in probabilities.items())
    per=[F(0)]*(k+1)
    for i,p in probabilities.items():
        for j,q in probabilities.items():
            if i>j:continue
            factor=(1+(i<j))*p*q/C(n,j)
            for a in range(i+1):
                per[(i+j)//2-a]+=C(i,a)*C(n-i,j-a)*factor
    assert sum(per)==1
    M,V,Z=[sum(C(h,b)*v for h,v in enumerate(per)) for b in (1,2,3)]
    assert M==u*(1-u/n)
    assert M>=F(N,2)*(1-F(N-1,N)**(2*k))
    assert probabilities[k]>=F(prod(range(n-k+1,n+1)),n**k)
    if k>=1:
        assert V<=M*(M-F(1,2))/2 and 3*Z*M>=V*(2*V-M)
        if N>=3 and d>=2:
            upper=(1-F(1,n))*M*M/2-M/4
            upper-=F(n*(n-1),32)*(1-4*M/n)**2*(1-(1-F(1,(N-1)**2))**(2*k))
            assert V<=upper
    return probabilities[k],u,[1,M,V,Z]

def check(N,d,k):
    n=2*N
    rows=[stats(N-i,d-i,k-i) for i in range(min(k,d-1)+1)]
    t=[]
    rest=[F(1)]*(N+1)
    last=F(0)
    for i,(rho,u,mom) in enumerate(rows):
        if i:
            assert rows[i-1][0]<=rho and rows[i-1][1]<=u+1
        if i>=4:continue
        R=N-i
        v=value(R,d-i,k-i)
        h=F(4**i,prod(range(n-2*i+1,n+1))*v[R]**2)
        alpha=rest[R]/v[R]**2
        t.append(alpha/h)
        rest=[(rest[a]-alpha*v[a]**2)/(R*R-a*a) for a in range(R)]
        assert sum((-1)**(i-j)*t[j]*rows[j][2][i-j] for j in range(i+1))==int(i==0)
        last=alpha-last
        assert last>0 or i==k
        if i==k:assert last==0
    return len(rows)-1,min(4,k)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    stop=int(sys.argv[1]) if len(sys.argv)>1 else 20
    cases=pairs=edges=0
    for N in range(5,stop+1):
        for d in range(5,N+1):
            for k in range(1,N+1):
                a,b=check(N,d,k)
                cases+=1
                pairs+=a
                edges+=b
        if N%4==0:print(N,cases,pairs,edges,flush=True)
    out=dict(passed=True,limit=stop,cases=cases,adjacent_pairs=pairs,early_edges=edges)
    print(out)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
