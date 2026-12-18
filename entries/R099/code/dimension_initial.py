"""Exploratory screen at r=m for n>=16. Necessary conditions ONLY.
Run with Python 3.12. A survivor is not a code and is not a counterexample."""
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
import json
@lru_cache(None)
def F(v):
    return max([0]+[i+F(i)+F(v-i) for i in range(1,v//2+1)])
@lru_cache(None)
def odd(n,v):
    return max([-1]+[2*v-g+J(n,v-g) for g in range(n//2+1,v+1,2)])
@lru_cache(None)
def J(n,v):
    return min(F(2*v)//2,max(F(v),odd(n,v)))
def minimum(n,v,b,cap):
    w=n//2*(n//2-v)+2*b
    for s in range(2,min(v,n,b+1)+1):
        R=min(b-s+1,(3*v-2*s-2)//2,(b-(s+1)//2)//2,cap)
        if R>=0 and (n+2-2*s)*(n-3)*(n-5)-R*(n-6)*(n-5)-30*(b-s+1-R)<=3*w*(n-5):
            return s
    return None
def screen(n):
    last=n*n//8
    survivors=set()
    stages=[0]*5
    for v in range(2,last+1,2):
        for b in range(max(1,n*(v-n//2)//4),J(n,v)+1):
            w=n//2*(n//2-v)+2*b
            if w<0 or (w and (n-w)*(n-3)>6*b):continue
            stages[0]+=1
            t=minimum(n,v,b,b)
            if not t:continue
            stages[1]+=1
            if 2*t-4>v:continue
            stages[2]+=1
            # If 4 disjoint edges are impossible, R<=12. This
            # relaxation need not enumerate the actual matching size.
            if 4*t-24>v:
                t=minimum(n,v,b,12)
                if not t or 2*t-4>v:continue
            stages[3]+=1
            if 3*t-12>v:
                t=minimum(n,v,b,6)
                if not t or 2*t-4>v:continue
            stages[4]+=1
            survivors.add((v,b,t))
    return stages,sorted(survivors)
def degree_profiles(a,c,b,t):
    # All positive non-increasing lists of length a, sum b, entries at most c.
    def gen(M,k,s,prefix):
        if not k:
            if not s:yield prefix
            return
        for d in range(min(M,s-k+1),0,-1):
            if k*d<s:break
            if d*(t-d-1)>2*(a-1):continue
            if prefix and d+prefix[0]>c+2:continue
            yield from gen(d,k-1,s-d,prefix+(d,))
    return [z for z in gen(c,a,b,()) if sum(d*(d-1) for d in z)<=2*c*(c-1)]
def check_degrees(n,v,b,t):
    assert b>odd(n,v)
    assert b>max(F(i)+F(v-i) for i in range(1,v))
    possibilities=[]
    for a in range(1,v//2+1):
        c=v-a
        X=degree_profiles(a,c,b,t)
        Y=degree_profiles(c,a,b,t)
        if X and Y:
            for x in X:
                for y in Y:
                    assert any(d+h[d-1]<t for g,h in [(x,y),(y,x)] for d in g)
            possibilities.append(dict(side=a,left=X,right=Y))
    return possibilities
def check():
    rows=[]
    for n in [16,32,64,128]:
        stages,T=screen(n)
        print(n,stages,len(T),T[:30],flush=True)
        rows.append(dict(n=n,stages=stages,survivors=T))
    return dict(status='preliminary',results=rows)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    Path(__file__).with_suffix('.json').write_text(json.dumps(check(),indent=2)+'\n',encoding='utf8')
