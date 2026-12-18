"""Standalone proof checker for symmetric_directions.json, using no other project code.
Compute integers on a tensor grid, use Newton coefficients in both variables.
No floating point or symbolic packages. Run with -I -B, not -O.
"""
from pathlib import Path
from math import prod,lcm
import sys,json,hashlib

def exact(a,b):
    c,d=divmod(a,b)
    assert not d
    return c

def horner(v,x):
    t=0
    for a in reversed(v):t=a+x*t
    return t

def verify_rows(m,data):
    assert len(data)==m+2
    deg=[max(map(len,row))-1 for row in data]
    for j,row in enumerate(data):
        assert len(row)==j+1 and row[-1][0]>0 and min(row[-1])>=0
        assert all(not p for i,p in enumerate(row) if (i-j)%2)
        for a in range(1-j,j,2):assert not sum((v[0] if v else 0)*a**h for h,v in enumerate(row))
    assert deg[-1]==0
    # Confirm transformed shapes at enough r,t nodes for polynomial identities.
    for r in range(3*max(deg)+3):
        for j in range(1,m+2):
            X=(r+j)**2
            a,b=[[horner(p,r) for p in data[i]] for i in (j,j-1)]
            u=[horner(p,r+1) for p in data[j-1]]
            v=[horner(p,r+1) for p in data[j-2]] if j>=2 else None
            c=(b[-3]*a[-1] if j>=3 else 0)-(a[-3]*b[-1] if j>=2 else 0)
            d=X*a[-1]*b[-1]-c
            for t in range(j+2):
                A=horner(a,t)*b[-1]
                B=horner(b,t)*a[-1]
                assert (t*A+(X-t*t)*B)*u[-1]==horner(u,t)*d
                if v:assert (t*B-A)*v[-1]==horner(v,t)*c
                else:assert t*B-A==0
    return deg

def nodes(m):
    xs=sorted(i*i for i in range(-m,m+1,2))
    L=lcm(*range(1,2*m+1))*prod(u-v for i,u in enumerate(xs) for v in xs[:i] if u!=v)
    return xs,L
def newton(m,r,b,xs,L):
    R=m+r
    N=R+b
    clear=L*prod((R-i)*(N+i+1) for i in range(m))**2
    num=clear*prod(j*j for j in range(R+1,N+1))
    values=[]
    deriv={}
    for x in xs:
        if x in deriv:
            values.append(values[-1])
            continue
        den,dp=1,0
        for j in range(R+1,N+1):
            u=j*j-x
            den,dp=den*u,dp*u+den
        w=exact(num,den)
        values.append(w)
        if x:deriv[x]=exact(w*dp,den)
    col=values
    coef=[col[0]]
    for h in range(1,m+1):
        col=[exact(col[i+1]-col[i],xs[i+h]-xs[i]) if xs[i+h]!=xs[i] else deriv[xs[i]]
             for i in range(m+1-h)]
        coef.append(col[0])
    return coef

def inputs(data,r,k):
    x=[(r+j)**2 for j in range(k+1)]
    Y=[]
    for j in range(1,k+1):
        p=[horner(q,r) for q in data[j]]
        vals=[horner(p,r+i)**2 for i in range(j+1)]
        assert vals[-1]>0
        Y.append((p[-1]**2,vals))
    return x,Y

def evaluate(data,xs,coef):
    x,Y=data
    v=[]
    for t in x:
        w=coef[-1]
        for a,b in zip(reversed(xs[:-1]),reversed(coef[:-1])):
            w=b+(t-a)*w
        v.append(w)
    e=coef[-1] if len(coef)==len(x) else 0
    out=[]
    for j in range(len(x)-1,0,-1):
        lead,p=Y[j-1]
        e=v[j]*lead-p[j]*e
        out.append(e)
        v=[exact(v[i]*p[j]-p[i]*v[j],x[j]-x[i]) for i in range(j)]
    assert v[0]==e
    return out[::-1]

def diff(col):
    result=[]
    while col:
        result.append(col[0])
        col=[y-x for x,y in zip(col,col[1:])]
    return result

def verify(m,data):
    deg=verify_rows(m,data)
    xs,L=nodes(m)
    # degree of the positive multiplier for each reduction
    C=[2*(deg[j]+j) for j in range(m+1)]
    bounds=[4*m+sum(C[j:]) for j in range(1,m+1)]
    matrix=[[[] for _ in range(2*m+1)] for j in range(m)]
    for r in range(max(bounds)+2):
        ctx=inputs(data,r,m)
        vals=[evaluate(ctx,xs,newton(m,r,b,xs,L)) for b in range(2*m+2)]
        for j,row in enumerate(zip(*vals)):
            if r>bounds[j]+1:continue
            dv=diff(list(row))
            assert not dv[-1]
            for v,arr in zip(dv,matrix[j]):arr.append(v)
    stats=[]
    digest=hashlib.sha256()
    def verify_column(col):
        a=diff(col)
        assert not a[-1]
        assert min(a)>=0
        for v in a:
            bits=v.to_bytes((v.bit_length()+7)//8,'little')
            digest.update(len(bits).to_bytes(4,'little'))
            digest.update(bits)
        return sum(u>0 for u in a)
    for j,cols in enumerate(matrix):
        assert cols[0][0]>0
        stats.append(sum(verify_column(c) for c in cols))
    tail=[]
    for k in range(1,m):
        # H_k=1. Radius shift gives r = m+1-k + a, a>=0.
        bd=[sum(C[j:k+1]) for j in range(1,k+1)]
        a=[evaluate(inputs(data,m+1-k+h,k),[],[1]) for h in range(max(bd)+2)]
        for j,col in enumerate(zip(*a)):
            assert col[0]>0
            tail.append(verify_column(list(col[:bd[j]+2])))
    result=dict(m=m,grid=[max(bounds)+2,2*m+2],bounds=bounds,positive=stats,
                tail_positive=tail,coefficients_sha256=digest.hexdigest())
    print(m,sum(stats),sum(tail),result['grid'],flush=True)
    return result
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without optimization')
    src=Path(__file__).with_name('symmetric_directions.json')
    records=json.loads(src.read_text(encoding='utf8'))
    assert len(records)>=12
    results=[verify(i+1,T) for i,T in enumerate(records)]
    out=dict(passed=True,limit=len(records),directions_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
             records=results)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
