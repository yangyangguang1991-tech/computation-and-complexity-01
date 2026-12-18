"""Exact verification for rank eight on arbitrary registers. Python >= 3.10."""
from itertools import combinations_with_replacement
from math import prod
from pathlib import Path
from json import loads

sets = tuple(a for a in range(256) if a.bit_count()==4)
def is_plane(a):
    u=0
    for i in range(8):
        if a>>i&1: u^=i
    return int(u==0)
m0 = tuple(map(is_plane,sets))

def constraints():
    for mask in range(256):
        k=mask.bit_count()
        if k==3:
            yield [int(a&mask==mask) for a in sets]+[1]
        if k==5:
            yield [int(a&mask==a) for a in sets]+[1]
        if k==6:
            for i in range(8):
                if mask>>i&1:
                    yield [int(a&mask==a and a>>i&1) for a in sets]+[2]

def row(q):
    # The coefficient of this array in the product expansion is 1/prod_j(nu_j!).
    return tuple(prod(max(0,(a&((2<<j)-1)).bit_count()-i) for i,j in enumerate(map(int,q))) for a in sets)

def targets():
    pairs=('01','02','11','12')
    bad={u+'66' for u in pairs}|{'0256'}
    for t in combinations_with_replacement('01234567',4):
        q=''.join(t)
        w=row(q)
        if any(w) and q not in bad:yield q,w
    for u in pairs:
        p,q=u+'66',u+'77'
        yield p+'+'+q,tuple(a+b for a,b in zip(row(p),row(q)))
    for q in ('0277','0556'):
        yield '2*0256+'+q,tuple(2*a+b for a,b in zip(row('0256'),row(q)))

def verify(data):
    C=list(constraints())
    V=dict(targets())
    assert len(C)==280 and len(sets)==70 and sum(m0)==14
    assert all(sum(a*b for a,b in zip(m0,r))<=r[-1] for r in C)
    assert set(data)==set(V)
    maxscale=maxweight=nnz=0
    for q,v in V.items():
        cert=data[q]
        assert type(cert) is list and len(cert)%2==1 and all(type(k) is int for k in cert)
        scale,*pairs=cert
        assert scale>0
        maxscale=max(scale,maxscale)
        w=[0]*71
        for j,h in zip(pairs[::2],pairs[1::2]):
            assert 0<=j<len(C) and h>0
            for i,x in enumerate(C[j]): w[i]+=h*x
            maxweight=max(h,maxweight)
            nnz+=1
        assert all(a>=scale*b for a,b in zip(w,v)),q
        assert w[-1]==scale*sum(a*b for a,b in zip(m0,v)),q
    return dict(sets=len(sets),planes=sum(m0),constraints=len(C),nonzero_monomials=len(V)-1,
                individual=len(V)-6,combined=6,certificates=len(V),comparisons=len(V)*71,
                positive_multipliers=nnz,max_scale=maxscale,max_weight=maxweight)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    from json import dumps
    path=Path(__file__).resolve().with_name('spectrum_e27_dual.json')
    print(dumps(verify(loads(path.read_text(encoding='utf-8'))),indent=2))
