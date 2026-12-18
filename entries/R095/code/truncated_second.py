"""Reconstruct the query states without subset spectra, binomial coefficients
or Krawtchouk tables. Compare each stage's edge digest with truncated_verify.json."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import hashlib,json

def terminal(j,t):
    return F(prod(t-j+1+2*i for i in range(j)))
def check(record):
    N=record['N']
    # Only nonnegative radii are needed, using parity throughout.
    V=[[terminal(N-l,t) for t in range(N-l+1)] for l in range(N+1)]
    V[0]=[t*terminal(N-1,t) for t in range(N+1)]
    out=hashlib.sha256()
    incoming=None
    for k in range(N,0,-1):
        # Triangular interpolation from the remaining norm at each radius.
        rest=[F(1)]*(N+1)
        alpha=[]
        for l in range(k+1):
            r=N-l
            coeff=rest[r]/V[l][r]**2
            assert coeff>=0
            alpha.append(coeff)
            rest=[(rest[t]-coeff*V[l][t]**2)/(r*r-t*t) for t in range(r)]
        assert not any(rest)
        if incoming is not None:assert incoming==alpha
        e=[]
        prev=F(0)
        for a in alpha:
            prev=a-prev
            e.append(prev)
        assert e.pop()==0 and min(e)>0
        out.update(str(e).encode('ascii'))
        # Recover leading coefficient by finite differences at nonnegative radii.
        def normalize(row,j):
            assert len(row)>j
            diff=row[:]
            fact=1
            for a in range(1,j+1):
                diff=[y-x for x,y in zip(diff,diff[1:])]
                fact*=a
            assert len(set(diff))==1 and diff[0]
            c=diff[0]/fact
            return c,[z/c for z in row]
        incoming=[F(0)]*k
        nxt=[]
        for l in range(k):
            r=N-l
            a,b=V[l],V[l+1]
            first=[(t*a[t]+(r*r-t*t)*b[t])/r for t in range(r)]+[a[-1]]
            d,q=normalize(first,k-l-1)
            incoming[l]+=d*d*e[l]
            nxt.append(q)
        for l in range(k):
            r=N-l
            a,b=V[l],V[l+1]
            second=[(a[t]-t*b[t])/r for t in range(r)]
            if not any(second):continue
            assert l+1<k
            c,q=normalize(second,k-l-2)
            assert q==nxt[l+1]
            incoming[l+1]+=c*c*e[l]
        V=nxt
    assert incoming==[1] and V==[[1]*(N+1)]
    assert out.hexdigest()==record['edge_hash']
    return out.hexdigest()

if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    src=Path(__file__).with_name('truncated_verify.json')
    records=json.loads(src.read_text(encoding='utf8'))['records']
    assert [v['N'] for v in records]==list(range(2,31))
    digest=hashlib.sha256()
    for rec in records:
        digest.update(bytes.fromhex(check(rec)))
        if rec['N']%5==0:print('matched',rec['N'],flush=True)
    result=dict(passed=True,min_N=2,max_N=30,matched_edges=sum(t['edges'] for t in records),
                hash_of_edge_digests=digest.hexdigest())
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
