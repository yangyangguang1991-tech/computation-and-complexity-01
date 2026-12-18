"""Independently synthesize the odd-weight function excluding 1,3,n-3,n-1 by a
root-product terminal condition and backward rational interpolation."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import hashlib,json

def terminal(j,t):
    return F(prod(t-j+1+2*i for i in range(j)))
def check(N):
    # Only nonnegative radii are needed, using parity throughout.
    V=[[terminal(N-l,t) for t in range(N-l+1)] for l in range(N+1)]
    for l in range(4):
        V[l]=[t**(4-l)*terminal(N-4,t) for t in range(N+1-l)]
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
        if k==N:
            for t in range(N+1):
                pr=F(0)
                w=1
                for l in range(N+1):
                    if not w:break
                    if l>=5 and l%2==1:pr+=w*alpha[l]*V[l][t]**2
                    w*=(N-l)**2-t*t
                assert pr==int((N-t)%2==1 and N-t>=5)
        e=[]
        prev=F(0)
        for a in alpha:
            prev=a-prev
            e.append(prev)
        assert e.pop()==0 and min(e)>0
        out.update(str(e).encode('ascii'))
        # The normalized top amplitude has nonnegative Fourier coefficients.
        # Krawtchouk orthogonality as a signed sum over weights, no moment inputs.
        from math import comb
        def comb0(n,i):return comb(n,i) if 0<=i<=n else 0
        pieces=[]
        for b in range(k%2,k+1,2):
            z=0
            for x in range(2*N+1):
                v=V[0][abs(N-x)]*(-1 if x>N and k%2 else 1)
                z+=v*comb(2*N,x)*sum((-1)**i*comb0(x,i)*comb0(2*N-x,b-i) for i in range(b+1))
            pieces.append(z/(2**(2*N)*V[0][-1]))
        assert min(pieces)>=0 and sum(pieces)==1
        assert pieces[-1]>0
        chain=[]
        for l in range(min(k,4)+1):
            chain.append(F(prod(range(2*N-k-l+1,2*(N-l)+1)),2**(k-l)*V[l][-1]))
        assert chain==sorted(chain) and chain[0]==pieces[-1]
        if k>=4:assert alpha[2]>alpha[1]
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
    return out.hexdigest()

if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    records=[]
    for N in range(5,37):
        records.append(dict(N=N,edges=N*(N+1)//2,sha256=check(N)))
        if N%5==0:print(N,flush=True)
    result=dict(passed=True,min_N=5,max_N=36,edges=sum(t['edges'] for t in records),records=records)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
