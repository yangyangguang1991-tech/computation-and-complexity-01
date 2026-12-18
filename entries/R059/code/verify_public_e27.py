"""Integer-only dual verifier for the E27 theorem on five arbitrary deviations.
Run in Python 3.10+ with assertions enabled.
"""
import itertools as it
from itertools import combinations_with_replacement as cwr
from functools import lru_cache
from collections import Counter
from pathlib import Path
import json,gzip
from math import gcd,factorial,prod
from itertools import combinations as cmb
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
def CB(h):
    points=[15-i if i<h else i-h for i in range(5)]
    def D(e):
        ds={points[i]^points[j] for i,j in cmb([i for i in range(5) if (e>>i)&1],2)}
        if e in F and len(ds)!=3:return set()
        return ds
    return tuple([1]+[int(bool(D(e)))for e in F]+[int(bool(D(e)&D(f))) if e in E else int(D(e)==D(f) and bool(D(e)))for e,f in idx])

@lru_cache(None)
def first_extra():
    rows=[]
    for j in J:
        pair=A^j
        es=[e for e in E if e&j==e]
        fs=[f for f in E if f&pair and f&j]
        ws=sum(W(e,f)for e in es for f in fs)
        st=sum(W(e,pair)for e in es)
        sf=sum(W(e,f|pair)for e in es for f in es)
        rows.append(2*st+3*ws-2*sf)
    
    return rows

@lru_cache(None)
def second_extra():
    rows=[]
    for j in J:
        pair=A^j
        es=[e for e in E if e&j==e]
        fs=[f for f in E if f&pair and f&j]
        ws=sum(W(e,f)for e in es for f in fs)
        st=sum(W(e,pair)for e in es)
        sf=sum(W(e,f|pair)for e in es for f in es)
        rows.append(2*st+3*ws-2*sf)
        rows.append(st+ws-sf)
        rows.append(st+sum(W(pair,g)for g in fs)-sum(W(pair,f|pair)for f in es))
    def star(a,i):return [e for e in E if e&a==e and e&i]
    for a in F:
        matches=[(e,a^e)for e in E if e&a==e and e<(a^e)]
        rows.append(sum(W(e,f)for e,f in matches)-m[a])
        for e in E:
            for i in (1,2,4,8,16):
                if a&i:rows.append(sum(W(e,f)for f in star(a,i))-W(e,a))
    sels=[[e]for e in E]+[star(A,i)for i in (1,2,4,8,16)]+[[e for e in E if e&j==e]for j in J]+[star(a,i)for i in (1,2,4,8,16)for a in F if a&i]
    for a in F:
        matches=[(e,a^e)for e in E if e&a==e and e<(a^e)]
        for e,f in matches:
            ctr=[g for g in E if g&a==g and g not in (e,f)]
            for sel in sels:
                rows.append(W(e,f)+sum(sum(W(l,g)for g in ctr)-W(l,a)for l in sel))
    return rows


@lru_cache(None)
def constraints(bits):
    common=cond(bits)+first_extra()+second_extra()
    extraR=[]
    Z={p:Row({i+231:1})for i,p in enumerate(cmb(F,2))}
    def ext(x):return x
    def z(a,b):return ext(W(a,a)) if a==b else Z[min(a,b),max(a,b)]
    for a,b in cmb(F,2):extraR.append(z(a,b)-ext(W(a,b)))
    for a in F:
        extraR.append(ext(m[a])-sum(z(a,b)for b in F))
        for j in J:
            extraR.append(ext(m[a]-M0(a,j))-sum(z(a,b)for b in F if b&j==j))
    for j,k in cwr(J,2):
        rr=sum((z(a,b)for a in F for b in F if a&j==j and b&k==k),start=Row())
        extraR.append(ext(tr0(j)+tr0(k)-o-M0(j,k))+rr)
    low=0
    for i,x in enumerate(bits):
        if x or i==4:
            group=sorted(A^(1<<j)for j in range(low,i+1));low=i+1
            for a,b in cmb(group,2):
                for c in F:extraR.append(z(a,c)-z(b,c))
                extraR.append(ext(m[a]-m[b])-sum(z(a,c)-z(b,c)for c in F))
    for t in (1,2,4,8,16):
        star=[i for i in E if i&t]
        fs=[a for a in F if a&t]
        fs3=3*sum(m[a]for a in fs)
        extraR.append(ext(fs3-sum(W(i,a) for i in star for a in F)))
        extraR.append(ext(4*o+fs3-sum(W(i,j)for i in star for j in E)))
        extraR.append(ext(sum(W(i,j)for i in star for j in E if not j&t)-fs3))
    return common+extraR


def exponents(h):
    # Enumerate raw terms before the change of variables. Use products of
    # monomials through masks and merge equal exponent vectors.
    cb=CB(h)
    assert sum(cb[1:6])==1 and len(cb)==231
    raw={}
    alpha=2 if h<=2 else 6
    def add(row,*sets):
        x=tuple(sum((a>>i)&1 for a in sets) for i in range(5))
        raw[x]=raw.get(x,Row())+row-(row@cb)*o
    for a in F:
        for d in range(32):
            if d&a==d:add(3*2**(4-d.bit_count())*m[a],a,d)
        add(4*(alpha+2)*m[a],a)
        for i in range(5):add(8*m[a],a,1<<i)
    for e,f in cwr(U,2):
        k=(alpha if e in E and f in E else 1)*(4 if e==f else 8)
        add(k*W(e,f),e,f)
    return {x:v for x,v in raw.items()if v}

@lru_cache(None)
def compositions(n,k):
    if k==0:return ((),) if n==0 else ()
    return tuple((i,)+t for i in range(n+1)for t in compositions(n-i,k-1))

@lru_cache(None)
def suffix_count(x,p,slack):
    # Expand the suffixes from the narrowest one first.
    # The slack factors are full sums, also containing the last
    # indeterminate on the negative side.
    assert sum(x)+slack==sum(p)
    rem=0;num=factorial(slack)
    for i in reversed(range(len(x))):
        rem+=p[i]
        if x[i]>rem:return 0
        if x[i]:num*=rem
        if x[i]==2:num*=rem-1
        rem-=x[i]
    denom=prod(factorial(l)for l in p)
    assert num%denom==0
    return num//denom

def targets(h):
    out={}
    for x,v in exponents(h).items():
        s=sum(x[:h])
        pos=[(p,suffix_count(x[h:],p,0))for p in compositions(sum(x[h:]),5-h)]
        for q in compositions(2*h,h+1):
            left=(-1)**s*suffix_count(x[:h],q,2*h-s)
            if left==0:continue
            for p,right in pos:
                if right==0:continue
                key=q[:-1]+p+q[-1:]
                val=out.setdefault(key,{})
                k=left*right
                for i,a in v.items():val[i]=val.get(i,0)+k*a
    return {p:Row({i:k for i,k in v.items()if k})for p,v in out.items()if any(v.values())}

def signature(h,p):
    return tuple(int(p[i]>0 or i in(h-1,4))for i in range(5))

def system(h,all_rows):
    # Replace each of three middle coefficients by two comparisons
    # against its immediate neighbors. Both side terms are also checked.
    for p,v in all_rows.items():
        key=','.join(map(str,p))
        bits=signature(h,p)
        if h==3 and p[:3]==(0,1,5)and p[3]<3 and p[4]==3-p[3] and p[5]==0:
            for d in (-1,1):
                u=p[:4]+(p[4]+d,0)
                assert signature(h,u)==bits
                yield bits,key+('+'if d==1 else '-'),v+2*all_rows[u]
            continue
        if h==5 and p[4]==9 and p[1]+p[2]==1:
            r=(0,0,0,0,10,0)
            assert r in all_rows
            v=v-2*all_rows[r]
        yield bits,key,v

def check_one(h,cert):
    source=targets(h)
    rows_checked=weights=0
    keys=set();maximum=0
    for sig,key,v in system(h,source):
        assert key not in keys
        keys.add(key)
        rows=constraints(sig)
        l,*w=cert[key]
        assert type(l)is int and l>0 and len(w)%2==0
        maximum=max(maximum,l)
        d=gcd(*v.values())
        assert d>0
        residual=[0]*241
        for i,t in v.items():residual[i]=l*(t//d)
        for i,x in zip(w[::2],w[1::2],strict=True):
            assert type(i)is int and 0<=i<len(rows)and type(x)is int and x>0
            for j,t in rows[i].items():residual[j]+=x*t
            weights+=1
        assert not any(residual),(h,key,residual)
        rows_checked+=1
    assert keys==cert.keys()
    return dict(monomials=len(source),dual_identities=rows_checked,
                positive_weights=weights,largest_multiplier=maximum)

def check(file):
    cert=json.loads(gzip.decompress(Path(file).read_bytes()))
    assert set(cert)==set('12345')
    results={k:check_one(int(k),cert[k])for k in sorted(cert)}
    return dict(downward_deviations=results,columns=241,
                integer_comparisons=241*sum(x['dual_identities']for x in results.values()))

if __name__=='__main__':
    name='public_e27_dual.json.gz' if Path(__file__).stem.startswith('verify_') else 'e27_57cert.json.gz'
    print(json.dumps(check(Path(__file__).with_name(name)),indent=2))
