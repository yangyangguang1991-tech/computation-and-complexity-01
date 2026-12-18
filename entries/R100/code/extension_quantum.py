"""Construct the quantum examples and independently test Knill--Laflamme.
No floating point, normalized state preparation or oracle is needed. All
basis matrices below are given up to invertible changes of column basis.
The last bit of the even extension is punctured in actual qubit words."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import lcm
from pathlib import Path
import json

def model(n,kept):
    """P_f in the paper. kept counts the unchanged base pairs beyond 0,1."""
    assert n>=16 and n&(n-1)==0 and 0<=kept<=n//4-2
    m=n//2
    half=(1<<m)-1
    switch={12^(3<<(2*j)) for j in range(2+kept,m//2)}
    def member(x):
        a=x&half
        y=a^(x>>m)
        if y.bit_count()%2 or a.bit_count()%2!=int(y in switch):return False
        syn=0
        while y:
            b=y&-y
            syn^=b.bit_length()-1
            y^=b
        return syn==0
    return member,3<<m,12<<m
def graph(n,member,u,v):
    masks=[(1<<i)|(1<<j) for i,j in combinations(range(n),2)]
    assert not member(u) and not member(v) and (u^v).bit_count()>=4
    a={x for x in masks if member(u^x)}
    b={x for x in masks if member(v^x)}
    assert len(a)==len(b)==n//2
    return a,b,{u^x for x in a},{v^x for x in b}
def nullspace(rows,labels):
    """Return sparse integer basis of the common kernel by rational RREF."""
    n=len(labels)
    mat=[[Fraction(r.get(y,0)) for y in labels] for r in rows]
    piv=[]
    for k in range(n):
        j=len(piv)
        p=next((i for i in range(j,len(mat)) if mat[i][k]),None)
        if p is None:continue
        mat[p],mat[j]=mat[j],mat[p]
        a=mat[j][k]
        mat[j]=[x/a for x in mat[j]]
        for i,row in enumerate(mat):
            if i==j or not row[k]:continue
            mat[i]=[x-row[k]*y for x,y in zip(row,mat[j])]
        piv.append(k)
    out=[]
    for k in range(n):
        if k in piv:continue
        col={k:Fraction(1)}
        for j,p in enumerate(piv):
            if mat[j][k]:col[p]=-mat[j][k]
        mul=lcm(*(t.denominator for t in col.values()))
        out.append({labels[i]:int(y*mul) for i,y in col.items()})
    return out

def verify_kl(n,columns):
    """Check every off-diagonal error block, including diagonal logical
    entries. The identity error is included. Puncture first."""
    allbits=(1<<(n-1))-1
    hits=defaultdict(list)
    for ix,col in enumerate(columns):
        for a,x in col.items():
            assert x and a.bit_count()%2==0
            z=a&allbits
            for err in range(n):
                hits[z^((1<<err)&allbits)].append((err,ix,x))
    values=defaultdict(int)
    for group in hits.values():
        if len(group)<2:continue
        for (a,i,x),(b,j,y) in combinations(group,2):
            if a==b:continue
            ix=(a,i,b,j) if a<b else (b,j,a,i)
            values[ix]+=x*y
    assert all(v==0 for v in values.values())
    return len(values)
def full_parent(n,member):
    assert n==16
    P={x for x in range(1<<n) if member(x)}
    assert len(P)==2048
    # On the punctured cube the balls must be pairwise disjoint and full.
    assert len({(x&32767)^((1<<i)&32767) for x in P for i in range(n)})==32768
    return P
def witness(n,kept,tau,full=False):
    assert tau in (1,2)
    m=n//2
    A=(1<<(n-1))//n
    member,u,v=model(n,kept)
    a,b,L,R=graph(n,member,u,v)
    D=L|R
    assert len(L&R)==2 and len(D)==n-2 and len(a&b)==4+2*kept
    # For each error mask, restrict its translate of u+tau*v to D.
    rows=[]
    for mask in sorted(a|b):
        row={}
        if mask in a:row[u^mask]=1
        if mask in b:row[v^mask]=tau
        assert set(row)<=D
        rows.append(row)
    basis=nullspace(rows,sorted(D))
    assert len(basis)==2+2*kept+int(tau==1)>0
    assert all(len(b)>1 for b in basis)
    # A second independent exterior direction would require these vectors
    # to vanish on D, impossible. Every outsider has m conflicts, and D
    # cannot contain a third conflict set by the proved overlap bound.
    assert all(set(z)<=D for z in basis)
    active=basis+[{u:1,v:tau}]
    K=A-len(D)+len(active)
    if full:
        P=full_parent(n,member)
        assert D<=P
        active.extend({p:1} for p in sorted(P-D))
        assert len(active)==K
    # Without full enumeration the omitted coordinate vectors cause no
    # off-diagonal entries: P is perfect and all conflicts are in D.
    zeros=verify_kl(n,active)
    assert zeros>0
    return K,zeros,basis
def run():
    checks=[]
    for n in [16,32,64]:
        A=(1<<(n-1))//n
        m=n//2
        member,u,v=model(n,0)
        base=full_parent(n,member) if n==16 else None
        dims={A}
        for h,t in [(0,u^((1<<n)-1)),(1,20<<m),(2,v)]:
            _,_,L,R=graph(n,member,u,t)
            assert len(L&R)==h
            dims.add(A-len(L|R)+2)
            if base:
                check=(base-(L|R))|{u,t}
                assert verify_kl(n,[{x:1} for x in check])==0
        zeros=0
        for kept in range(m//2-1):
            for tau in (1,2):
                k,c,basis=witness(n,kept,tau,n==16)
                assert k not in dims
                dims.add(k)
                zeros+=c
        assert dims==set(range(A-n+2,A-m+3))|{A}
        checks.append(dict(n=n,qubits=n-1,full=(n==16),coherent_examples=m-2,
                           proper_sizes=len(dims)-1,proper_min=min(dims),
                           proper_max=max(dims-{A}),top=A,cancelled_entries=zeros))
    K,_,basis=witness(32,6,1)
    return dict(passed=True,checks=checks,top_31=dict(dimension=K,
        puncture_index=31,coordinates='even extension',vector=[3<<16,12<<16],
        kernel_on_deleted_words=[sorted(d.items())for d in basis]))
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    obj=run()
    print(obj['checks'])
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
