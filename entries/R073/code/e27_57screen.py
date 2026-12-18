import itertools as it
from itertools import combinations_with_replacement as cwr
from math import prod
import numpy as np
from scipy.optimize import linprog
from functools import lru_cache
from scipy.sparse import csr_matrix
A=31
U=tuple(i for i in range(32)if 2<=i.bit_count()<=4)
E=tuple(i for i in U if i.bit_count()==2)
J=tuple(i for i in U if i.bit_count()==3)
F=tuple(i for i in U if i.bit_count()==4)
H=J+F
idx=tuple(cwr(E,2))+tuple(it.product(E,F))+tuple(cwr(H,2))
I=np.eye(len(idx)+6,dtype=np.int64)
o=I[0]
m=dict(zip(F,I[1:6]))
V={e:I[i+6]for i,e in enumerate(idx)}
def raw(e,f):
    if (e,f) in V:return V[e,f]
    return V[f,e]
@lru_cache(None)
def W(e,f):
    if f in E and e in H:e,f=f,e
    if e in E and f in J:return sum(raw(e,k)for k in E if k&f==k)
    return raw(e,f)
def tr(e):return m[e]if e in F else o
def tr0(e):return sum(tr(k)*(-1)**(k^e).bit_count() for k in H if k&e==e)
@lru_cache(None)
def M0(e,f):return sum(W(i,j)*(-1)**((i^e).bit_count()+(j^f).bit_count())for i in U if i&e==e for j in H if j&f==f)
@lru_cache(None)
def cond(p):
    out=[o,o-sum(m.values()),*m.values()]
    for e,f in it.combinations_with_replacement(E,2):out.append(raw(e,f))
    for e in E:
        for a in (*F,A):
            out.append(o+sum(W(e,z)for z in F if z&a==z)-sum(W(e,f)for f in E if f&a==f))
    for e in U:
        for f in H:
            out+=[M0(e,f),tr0(f)-M0(e,f)]
            if e in J and f in J:
                for a in F:
                    if a&e==e and a&f==f:out.append(o-2*m[a]+W(a,a)-M0(e,f))
    for i in [1,2,4,8,16]:
        for f in H:out.append(tr0(f)-sum(M0(e,f)for e in U if e&i))
    for i in range(1,32):
        out.append(0*o+sum(o-sum(W(e,f)for f in E if f&i==f)for e in E if e&i==e)+6*sum(m[z]for z in F if z&i==z))
    for i in H:out.append(tr0(i)-sum(M0(e,i)for e in F))
    for a in F:
        out.append(6*m[a]-sum(W(e,a)for e in E))
        for i in (1,2,4,8,16):
            out.append(3*m[a]-sum(W(e,a)for e in E if e&i))
    for i in (1,2,4,8,16):
        for e in E:out.append(o-sum(W(e,f)for f in E if f&i))
        for a in H:out.append(3*tr0(a)-sum(sum(M0(r,a)for r in U if r&e==e)for e in E if e&i))
    for a in H:
        out.append(6*tr0(a)-sum(sum(M0(r,a)for r in U if r&e==e)for e in E))
        for b in J:out.append(3*tr0(a)-sum(sum(M0(r,a)for r in U if r&e==e)for e in E if e&b==e))
    for e,f in it.combinations(E,2):out.append(W(e,e)+W(f,f)-2*W(e,f))
    for e,f in it.combinations(H,2):out.append(M0(e,e)+M0(f,f)-2*M0(e,f))
    low=0
    for i,x in enumerate(p):
        if x or i==4:
            group=sorted(A^(1<<j) for j in range(low,i+1))
            low=i+1
            out.append(m[group[0]]-sum(W(a,b)for a in group for b in group))
            for a,b in it.combinations(group,2):
                out.append(-1*W(a,b))
                out.append(m[a]-m[b])
    for a in F:
        for t in range(0,11):out.append(100*W(a,a)-20*t*m[a]+t*t*o)
    return np.stack(out)
from collections import Counter,defaultdict
from itertools import combinations as cmb
from math import gcd
def CB(h):
    points=[15-i if i<h else i-h for i in range(5)]
    def D(e):
        ds={points[i]^points[j] for i,j in cmb([i for i in range(5) if (e>>i)&1],2)}
        if e in F and len(ds)!=3:return set()
        return ds
    return np.array([1]+[int(bool(D(e)))for e in F]+[int(bool(D(e)&D(f))) if e in E else int(D(e)==D(f) and bool(D(e)))for e,f in idx])
@lru_cache(None)
def expand(d):
    if not d:return {(0,)*6:1}
    t=d[-1]
    result=Counter()
    for p,count in expand(d[:-1]).items():
        for i in t:
            q=list(p)
            q[i]+=1
            result[tuple(q)]+=count
    return result
def poly(h,alpha):
    X=CB(h)
    fac=[tuple(range(i,h if i<h else 5))for i in range(5)]
    den=tuple([*range(h),5])
    Y=defaultdict(lambda:np.zeros(len(I),np.int64))
    raw=defaultdict(lambda:np.zeros(len(I),np.int64))
    def term(v,*a):
        x=tuple(sorted(i for e in a for i in range(5)if e>>i&1))
        raw[x]+=v-(v@X)*o
    for a in F:
        for i in range(32):
            if i&a==i:term(3*2**(4-i.bit_count())*m[a],a,i)
        term(4*(alpha+2)*m[a],a)
        for i in range(5):term(8*m[a],a,1<<i)
    for e in U:
        for f in U:
            term(4*W(e,f)*(alpha if e in E and f in E else 1),e,f)
    for x,v in raw.items():
        r=sum(i<h for i in x)
        factors=(den,)*(2*h-r)+tuple(fac[i] for i in x)
        for p,num in expand(factors).items():
            Y[p]+=(-1)**r*num*v
    expand.cache_clear()
    groups=defaultdict(list)
    for p,v in Y.items():
        if not np.any(v):continue
        bits=tuple(int(p[i]>0 or i in (h-1,4))for i in range(5))
        groups[bits].append((p,v//gcd(*map(int,v))))
    return groups
import scipy.optimize._highspy._core as hs
def lpr(C,X):
    from scipy.sparse import csr_matrix
    assert np.min(C@X)>=0
    rows=np.flatnonzero(C@X==0)
    lp=hs._Highs()
    lp.setOptionValue("output_flag",False)
    lp.setOptionValue("threads",1)
    lp.setOptionValue("solver","simplex")
    lp.setOptionValue("simplex_strategy",4)
    n=C.shape[1]
    idx=np.arange(n,dtype=np.int32)
    lp.addVars(n,-np.ones(n),np.ones(n))
    M=csr_matrix(C[rows].astype(float))
    lp.addRows(len(rows),np.zeros(len(rows)),np.full(len(rows),1e30),M.nnz,M.indptr,M.indices,M.data)
    def run(v):
        lp.changeColsCost(n,idx,-v.astype(float))
        lp.run()
        value=-lp.getObjectiveValue()
        return value,lp,rows
    return run
def screen(h,alpha):
    bad=[]
    X=CB(h)
    groups=poly(h,alpha)
    n=sum(map(len,groups.values()))
    print('new',h,alpha,n,len(groups),flush=True)
    for bits,test in sorted(groups.items()):
        C=cond(bits)
        run=lpr(C,X)
        for p,v in test:
            val,lp,rows=run(v)
            if val>1e-6:bad.append((p,val))
    print(h,alpha,'fail',len(bad),Counter(sum(p[h:5])for p,v in bad),bad[:5],flush=True)
    import os
    os.makedirs('work', exist_ok=True)
    with open('work/e27_57bad'+str(h)+'a'+str(alpha)+'.txt','w')as fp:
        for p,v in bad:print(*p,round(v,6),file=fp)
if __name__=='__main__':
    import sys
    for i in map(int,sys.argv[1:]):screen(i,2 if i<3 else 6)
