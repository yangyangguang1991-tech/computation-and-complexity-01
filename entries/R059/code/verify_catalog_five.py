"""Integer-only dual verifier for the five positive deviations extension.
Run in Python 3.10+ with assertions enabled.
"""
import itertools as it
from itertools import combinations_with_replacement as cwr
from functools import lru_cache
from collections import Counter
from pathlib import Path
import json
assert __debug__

class Row(dict):
    def __add__(self,v):
        if v==0:return self
        result=Row(self)
        for k,x in v.items():
            if result.get(k,0)+x:result[k]=result.get(k,0)+x
            else:result.pop(k,None)
        return result
    __radd__=__add__
    def __mul__(self,u):
        return Row({k:x*u for k,x in self.items() if x*u})
    __rmul__=__mul__
    def __sub__(self,v):return self+v*(-1)
    def __matmul__(self,x):return sum(x[k]*v for k,v in self.items())

A=31
U=tuple(i for i in range(32)if 2<=i.bit_count()<=4)
E=tuple(i for i in U if i.bit_count()==2)
J=tuple(i for i in U if i.bit_count()==3)
F=tuple(i for i in U if i.bit_count()==4)
H=J+F
idx=tuple(cwr(E,2))+tuple(it.product(E,F))+tuple(cwr(H,2))
I=[Row({i:1}) for i in range(6+len(idx))]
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
    return out
def CB():
    def D(e):
        return {i^j for i,j in it.combinations([i for i in range(5) if (e>>i)&1],2)}if e not in F or e==15 else set()
    return list([1]+[int(e==15)for e in F]+[int(bool(D(e)&D(f))) if e in E else int(D(e)==D(f) and bool(D(e)))for e,f in idx])


@lru_cache(None)
def expand(indices):
    if not indices:return {(0,)*5:1}
    t=indices[-1]
    result=Counter()
    for p,count in expand(indices[:-1]).items():
        for i in range(t,5):
            q=list(p)
            q[i]+=1
            result[tuple(q)]+=count
    return result
def targets():
    out={}
    cb=CB()
    def add(row,*sets):
        labels=tuple(sorted(i for a in sets for i in range(5)if (a>>i)&1))
        if not 5<=len(labels)<=7:return
        v=row-(row@cb)*o
        for key,count in expand(labels).items():
            out[key]=out.get(key,Row())+count*v
    for a in F:
        for h in range(1,31):
            if h&a==h:add(3*2**(4-h.bit_count())*m[a],a,h)
        for i in range(5):add(8*m[a],a,1<<i)
    for e,g in cwr(U,2):
        add((4 if e==g else 8)*W(e,g),e,g)
    return {''.join(map(str,p)):v for p,v in out.items()if v}
def verify(cert):
    goal=targets()
    assert goal.keys()==cert.keys()
    weights=0;largest=0
    by_degree=Counter()
    for key,v in goal.items():
        p=tuple(map(int,key));by_degree[sum(p)]+=1
        rows=cond(tuple(int(x>0)for x in p))
        den,*dual=cert[key]
        assert type(den)is int and den>=1
        largest=max(den,largest);weights+=len(dual)
        q=den*v
        for i,x in dual:
            assert type(i)is int and 0<=i<len(rows)
            assert type(x)is int and x>0
            q+=x*rows[i]
        assert not q,(key,q)
    return dict(degrees=dict(sorted(by_degree.items())),positive_entries=weights,
                largest_multiplier=largest,columns=len(I),integer_equalities=len(goal)*len(I))

if __name__=='__main__':
    file='e27_56five.json' if Path(__file__).stem.startswith("e27_") else 'catalog_five_dual.json'
    print(json.dumps(verify(json.loads(Path(__file__).with_name(file).read_text(encoding="utf-8"))),indent=2))
