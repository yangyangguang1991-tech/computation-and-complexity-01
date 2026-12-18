"""Exact checker, no generator import, no third-party modules.
Python 3.10 or newer, leave assertions enabled."""
from pathlib import Path
from itertools import combinations,product
from math import comb,ceil
import hashlib,json
root=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Use Python without -O')
def rank(G,p):
    # Ordinary row operations, reducing *all* other rows.
    H=[list(x) for x in G]
    pos=0
    for j in range(len(G[0])):
        i=next((i for i in range(pos,len(H)) if H[i][j]%p),None)
        if i is None:continue
        H[i],H[pos]=H[pos],H[i]
        H[pos]=[x*pow(H[pos][j],-1,p)%p for x in H[pos]]
        for i in range(len(H)):
            if i!=pos and H[i][j]%p:H[i]=[(a-H[i][j]*b)%p for a,b in zip(H[i],H[pos])]
        pos+=1
    return pos
def check(d):
    n,t,r,l=(d[k] for k in ('n','t','r','l'))
    K=2**(n-r);L=1<<l
    full=d['kind']=='Pauli';nu=3 if full else 1
    A,B,P=([int(x,16) for x in d[k]] for k in ('A','B','P'))
    assert len(A)==r and len(B)==l and len(P)==int(full)*r and n>=r+l
    checks=A+B
    assert all(0<x<1<<(n*(2 if full else 1)) for x in checks)
    assert rank([list(map(int,format(x,'0%db'%(2*n)))) for x in checks],2)==r+l
    def sp(x,y):return (((x>>n)&y)^((y>>n)&x)).bit_count()%2
    def image(x):return sum(((x&row).bit_count()%2)<<j for j,row in enumerate(checks))
    assert all(not sp(x,y) for x,y in combinations(checks,2))
    assert all(not sp(x,y) for x,y in combinations(P,2))
    assert all(0<x<1<<(2*n) and image(x)==(1<<j) for j,x in enumerate(P))
    if not full:P=[1<<i for i in range(n)] # only check commutation here
    N=1<<r
    counts=[0]*N
    H=d['holes'];h=len(H);phase=d['phase']
    assert len(phase)==h and set(phase)=={0,1}
    pairs={(x^y):(i,j) for i,x in enumerate(H) for j,y in enumerate(H) if j>i}
    assert len(pairs)==comb(h,2) and not set(pairs).intersection(H)
    deg=[0]*h
    # Map Gaussian integers to the field of 1009 elements. Nonzero
    # determinants there certify nonzero determinants in characteristic zero.
    p=1009;ii=next(x for x in range(p) if (1+x*x)%p==0)
    psi=[ii**a%p for a in phase]
    graphs=[[] for b in range(L)]
    graphs[0].append(psi)
    sites=[]
    for i in range(n):
        x,z=1<<i,1<<(i+n)
        sites.append([(y,image(y)) for y in ((x,z,x^z) if full else (x,))])
    s=2*t
    # Enumerate physical positions directly, with no reliance on a ball product.
    for wt in range(1,s+1):
        for subset in combinations(sites,wt):
            for pattern in product(*subset):
                lab=tag=0
                for e,f in pattern:lab^=e;tag^=f
                a,b=tag%N,tag//N
                assert a
                counts[a]+=1
                if a in pairs:
                    i,j=pairs[a];deg[i]+=1;deg[j]+=1
                    assert not full or all(not sp(v,lab) for v in P)
                    if not b:assert phase[i]!=phase[j]
                    row=[0]*h;row[i]=psi[j];row[j]=psi[i]
                    graphs[b].append(row)
    assert sum(counts)==sum(comb(n,j)*nu**j for j in range(1,s+1))
    assert [a for a in range(1,N) if not counts[a]]==H
    ranks=[rank(X,p) for X in graphs]
    assert ranks==[h]*L
    assert d['E']==sum(deg)//2 and d['M']==max(deg) and h*L>max(deg)+1
    numer,denom={502:([120,187,201,262],4633),245:([0,0,5,1],26),32:([20,21,11],360)}[n]
    assert len(numer)==h and min(numer)>=0
    weights=numer.copy()
    for syn,(i,j) in pairs.items():
        weights[i]+=counts[syn]*numer[j]
        weights[j]+=counts[syn]*numer[i]
    assert max(weights)<=denom
    lo=(sum(numer)*K+denom-1)//denom
    assert lo>K//L
    return dict(n=n,sites='XYZ' if full else 'X',t=t,r=r,added_checks=l,H=H,nonzero_error_labels=sum(counts),
           crossing_counts=[counts[syn] for syn in pairs],degrees=deg,layer_vectors=[len(X) for X in graphs],
           ranks_mod_1009=ranks,imaginary_unit_mod_1009=ii,original_dimension=K,coherent_gain=K//L,
           dual_vector=numer,dual_denominator=denom,dual_products=weights,
           separate_sector_gain_lower_bound=lo,linear_or_stabilizer_gain=K)
if __name__=='__main__':
    b=(root/'sparse_examples.json').read_bytes()
    reports=[check(d) for d in json.loads(b)]
    assert [d['n'] for d in reports]==[502,245,32]
    s=json.dumps(dict(input_sha256=hashlib.sha256(b).hexdigest(),records=reports),indent=2)+'\n'
    (root/'sparse_audit.json').write_text(s,encoding='ascii')
    for d in reports:print(d)
