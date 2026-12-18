"""Standalone necessity check. 
Endpoint product filter, transposed interpolation, integer finite differences.
"""
import sys,json
from math import gcd,lcm,prod
from pathlib import Path
from fractions import Fraction as F

def clear(v):
    d=lcm(*(a.denominator for a in v))
    w=[int(a*d) for a in v]
    g=gcd(*w)
    assert g
    return [t//g for t in w]
def functional(rows,column):
    # Solve rows^T * w = column up to a nonzero scalar, using Bareiss elimination.
    n=len(column)
    assert len(rows)==n and all(len(x)==n for x in rows)
    a=[list(x)+[v] for x,v in zip(zip(*rows),column)]
    prev=1
    for k in range(n-1):
        l=next(i for i in range(k,n) if a[i][k])
        a[k],a[l]=a[l],a[k]
        p=a[k][k]
        for i in range(k+1,n):
            q=a[i][k]
            for j in range(k+1,n+1):
                a[i][j],d=divmod(p*a[i][j]-q*a[k][j],prev)
                assert not d
        prev=p
    w=[0]*n
    for k in reversed(range(n)):
        w[k]=F(a[k][n]-sum(a[k][j]*w[j] for j in range(k+1,n)),a[k][k])
    out=clear(w)
    rhs=[sum(row[j]*wi for wi,row in zip(out,rows)) for j in range(n)]
    assert clear(rhs)==column or clear(rhs)==[-t for t in column]
    return out

def test_vector(m,A):
    # Choose evaluation or derivative rows. The answer is a linear
    # combination of F(0),F(1),F'(1),...,F(m),F'(m).
    def W(d,t):
        return prod((m-h)**2-t*t for h in range(d))
    sym=all(-a in A for a in A)
    if not sym:
        jets=[(a,d) for a in sorted(A) for d in (0,1)]
        exps=list(range(2*m+2))
        rhs=[0]*(2*m+1)+[1]
    else:
        # Collect all equations for the label at the first deviation.
        radii=list(range(m,-1,-1))
        fail=next(t for t in radii if (t in A)!=((m-t)%2==0))
        label=fail in A
        points=[t for t in radii if t>=fail and (t in A)==label]
        opposite=set(range(-m,m+1))-set(A) if label else A
        # Rebuild admissible columns by root budget alone.
        cols=[]
        for j in range(m-fail+1):
            roots=[c for c in opposite if W(j,c)!=0]
            if len(roots)>m-j:continue
            assert len(roots)==m-j
            cols.append([W(j,t)*prod((t-c)**2 for c in roots) for t in points])
        assert len(cols)==len(points)-1
        cols.append([0]*(len(points)-1)+[1])
        w=functional(list(zip(*cols)),[0]*(len(points)-1)+[1])
        assert w[-1]!=0
        if label:
            out=[0]*(2*m+1)
            for t,c in zip(points,w):out[max(0,2*t-1)]=c
            return out
        jets=[(a,d) for a in sorted(A) if a>=0 for d in range(1+int(a>0))]
        exps=list(range(0,2*m+1,2))
        rhs=clear([sum(c*t**p for t,c in zip(points,w)) for p in exps])
    M=[[a**p if d==0 else (p*a**(p-1) if p else 0) for p in exps] for a,d in jets]
    wt=functional(M,rhs)
    out=[0]*(2*m+1)
    for (t,d),c in zip(jets,wt):
        if t==0:
            if not d:out[0]+=c
        else:
            out[2*abs(t)-1+d]+=(-c if d and t<0 else c)
    return clear(out)

def generate(m):
    # Match endpoint ratios using two independent lists of distances,
    # split by the parity of the distance (the interior has size 2m-1).
    def half(seq):
        seq=list(seq)
        tab={}
        for mask in range(1<<len(seq)):
            nodes=tuple(i for j,i in enumerate(seq) if mask>>j&1)
            if len(nodes)>=m:continue
            key=F(prod(i for i in nodes),prod(2*m-i for i in nodes))
            tab.setdefault((len(nodes),key),[]).append(nodes)
        return tab
    ev=half(range(2,2*m,2))
    od=half(range(1,2*m,2))
    for (k,f),left in ev.items():
        for L in left:
            for R in od.get((m-1-k,1/f),()):
                yield tuple(sorted([-m,m]+[y-m for y in L+R]))

def jet_values(m):
    row=[F(1)]+[F(1),F(0)]*m
    grid=[]
    for n in range(m+1,3*m+2):
        for h in range(1,m+1):
            i=2*h-1
            c=F(n*n,n*n-h*h)
            row[i+1]=c*(row[i+1]+2*h*row[i]/(n*n-h*h))
            row[i]*=c
        D=prod(n+h for h in range(1,m+1))**2
        grid.append([v*D for v in row])
    L=lcm(*(v.denominator for row in grid for v in row))
    return [[int(y*L) for y in x] for x in grid]

def run(m):
    grid=jet_values(m)
    counts={'endpoints':0,'concavity':0,'asym':0,'sym':0,'longest_prefix':0}
    roots=[]
    for A in generate(m):
        if A==tuple(range(-m,m+1,2)):continue
        counts['endpoints']+=1
        if all((m-i in A and i-m in A) for i in range(3)):
            counts['concavity']+=1
            continue
        counts['sym' if all(-a in A for a in A) else 'asym']+=1
        u=test_vector(m,A)
        v=[sum(c*x for c,x in zip(u,row)) for row in grid]
        assert any(v)
        d=[]
        while v:
            d.append(v[0])
            v=[b-a for a,b in zip(v,v[1:])]
        h=0
        while True:
            if d[0]==0:roots.append(dict(N=m+1+h,A=A))
            if min(d)>=0 or max(d)<=0:break
            d=[x+y for x,y in zip(d,d[1:]+[0])]
            h+=1
        counts['longest_prefix']=max(h,counts['longest_prefix'])
    r=dict(m=m,**counts,roots=roots)
    print(r if len(roots)<6 else (m,counts,len(roots)),flush=True)
    return r
if __name__=='__main__':
    if not __debug__:raise SystemExit('Use assertions')
    limit=int(sys.argv[1]) if len(sys.argv)>1 else 12
    report=[run(m) for m in range(1,limit+1)]
    out=dict(passed=all(not record['roots'] for record in report),records=report)
    dest=Path(__file__).with_suffix('.json') if limit==12 else Path(__file__).with_name('symmetric_explore_%d.json'%limit)
    dest.write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
