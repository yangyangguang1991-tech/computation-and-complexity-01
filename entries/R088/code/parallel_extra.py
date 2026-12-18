"""Additional exact checks for mixed deadlines, tilting and monotone tests."""
from fractions import Fraction as Q
from itertools import product
from collections import Counter,defaultdict
from math import prod
from pathlib import Path
import json
C=Counter()
sign=(-1,1)

def check(name,x):
    if not x: raise ArithmeticError(name)
    C[name]+=1

def transform(x,t):
    return (x+t)/(1+t*x)

def prob(x,a):
    return (1+x*a)/2

def law(a,b,x0,y0,m):
    # Explicit enumeration. At a target the posterior no longer changes.
    layer={(x0,y0):Q(1)}
    for i in range(m):
        nxt=defaultdict(Q)
        for (x,y),w in layer.items():
            if abs(x)==1 or abs(y)==1:
                nxt[x,y]+=w
                continue
            if i%2==0:
                if y==b[1]: z1,z2=1,a[-1]
                elif y==b[-1]: z1,z2=-1,a[1]
                else: z1,z2=a[1],a[-1]
                u=(x-z2)/(z1-z2)
                nxt[z1,y]+=w*u
                nxt[z2,y]+=w*(1-u)
            else:
                if x==a[1]: z1,z2=-1,b[1]
                else: z1,z2=1,b[-1]
                u=(y-z2)/(z1-z2)
                nxt[x,z1]+=w*u
                nxt[x,z2]+=w*(1-u)
            check('split',0<u<1)
        layer=dict(nxt)
    check('total',sum(layer.values())==1)
    return layer

def formula(a,b,x0,y0,m):
    if m<2: return Q(1)
    v=0
    for e in sign:
        p=(x0-a[-e])/(a[e]-a[-e])*(1+e*y0)/(1+e*b[e])
        s=e
        for j in range(m-2):
            side=(a,b)[j%2]
            p*=(1-s*side[s])/(1-s*side[-s])
            if j%2: s=-s
        v+=p
    return v

def local(rect):
    a,b=({-1:rect[0],1:rect[1]},{-1:rect[2],1:rect[3]})
    x0,y0=rect[4:]
    out=[]
    for m in range(2,10):
        d=law(a,b,x0,y0,m)
        unhit={z:w for z,w in d.items() if max(map(abs,z))<1}
        check('one_copy',sum(unhit.values())==formula(a,b,x0,y0,m))
        cond={}
        for c,g in product(sign,repeat=2):
            t=sum(w*prob(x,c)*prob(y,g) for (x,y),w in unhit.items())/prob(x0,c)/prob(y0,g)
            cond[c,g]=t
            if a==b and x0==y0==0 and a[1]==-a[-1]:
                check('input_formula', t==sum(unhit.values())*(1+(-1)**m*a[1]**2*c*g))
            for l in (Q(0),Q(11,12),Q(99,100)):
                u,v=l*c,l*g
                aa={s:transform(a[s],u) for s in sign}
                bb={s:transform(b[s],v) for s in sign}
                tilted=sum(w*(1+x*u)*(1+y*v) for (x,y),w in unhit.items())/(1+x0*u)/(1+y0*v)
                check('tilted_continuation',tilted==formula(aa,bb,transform(x0,u),transform(y0,v),m))
                if aa[1]*aa[-1]>0 or bb[1]*bb[-1]>0:
                    C['tilted_same_side']+=1
                for ss,tt in product(sign,repeat=2):
                    u1=(1-tt*aa[tt])/(1-tt*aa[-tt])
                    v1=(1-ss*bb[ss])/(1-ss*bb[-ss])
                    h=lambda s,y:(1+s*y)/(1+s*bb[s])
                    f=lambda r,x:(1-r*x)/(1-r*aa[-r])
                    check('tilted_flip',h(-ss,bb[ss])==v1 and f(tt,aa[tt])==u1)
                    check('tilted_pure',h(-ss,-ss)>0 and f(tt,-tt)>0)
        out.append((unhit,d,cond))
    return out

def tensor(rect1,rect2):
    a=local(rect1)
    b=local(rect2)
    for i,j in product(range(8),repeat=2):
        u,d,p=a[i]; v,e,r=b[j]
        def joint(x,y,g,h):
            return sum(w*z for X,w in x.items() for Y,z in y.items() if (X in u)==g and (Y in v)==h)
        check('joint_all',joint(d,e,False,False)==(1-sum(u.values()))*(1-sum(v.values())))
        check('joint_none',joint(d,e,True,True)==sum(u.values())*sum(v.values()))
        # Verify pointwise conditioning of the reference protocol by direct terminal weights.
        for c,g,l,t in product(sign,repeat=4):
            norm=prob(rect1[4],c)*prob(rect1[5],g)*prob(rect2[4],l)*prob(rect2[5],t)
            none=sum(w*z*prob(x,c)*prob(y,g)*prob(x2,l)*prob(y2,t)
                     for (x,y),w in u.items() for (x2,y2),z in v.items())
            check('joint_input',none==norm*p[c,g]*r[l,t])
    # Multi-affine interpolation from a symmetric interior cube.
    vals=list(product(sign,repeat=4))
    base=lambda s:prod(prob(m,x) for m,x in zip(rect1[4:]+rect2[4:],s))
    def row(z):return [base(s)*prod(1+x*y*Q(1,7) for x,y in zip(s,z)) for s in vals]
    matrix=list(map(row,vals))
    for j in range(16):
        k=next(i for i in range(j,16) if matrix[i][j])
        matrix[j],matrix[k]=matrix[k],matrix[j]
        for i in range(j+1,16):
            ratio=matrix[i][j]/matrix[j][j]
            matrix[i]=[t-ratio*u for t,u in zip(matrix[i],matrix[j])]
    check('rigidity_full_rank',all(matrix[i][i] for i in range(16)))

def monotone():
    # Enumerate ALL upward closed sets on up to four bits through their upper and lower sections.
    tables=[(0,),(1,)]
    for k in range(1,5):
        tables=[a+b for a in tables for b in tables if all(x<=y for x,y in zip(a,b))]
        check('dedekind',len(tables)==[2,3,6,20,168][k])
        cube=list(product((0,1),repeat=k))
        for cost in [[Q(1,k+1)]*k,[Q(j+1,k*(k+1)//2) for j in range(k)] if k>1 else [Q(1,2)]]:
            for mask in cube:
                z=[-v/(1-v) if flag else Q(1,3) for v,flag in zip(cost,mask)]
                old=[1 if flag else Q(1,2) for flag in mask]
                def weights(p):return [prod(h if bit else 1-h for h,bit in zip(p,b)) for b in cube]
                diff=[x-y for x,y in zip(weights(old),weights(z))]
                for f in tables:
                    check('monotone_vertex',sum(d for d,u in zip(diff,f) if u)>=0)
    # Outside the stated condition a local vertex comparison can fail.
    q=Q(3,5)
    check('invalid_extension_detected',3*q*q*(1+q)-q**3>1)

if __name__=="__main__":
    rows=[tuple(map(Q,v.split())) for v in ('-1/3 1/3 -1/3 1/3 0 0','-4/5 1/5 -4/5 1/2 0 0','-1/6 2/7 -3/4 4/9 1/11 -1/3','-2/9 2/3 -7/10 4/5 -1/9 2/5')]
    tensor(*rows[:2])
    tensor(*rows[2:])
    monotone()
    report=json.dumps(dict(passed=True,counts=dict(sorted(C.items()))),indent=2)
    Path(__file__).with_suffix('.json').write_text(report+'\n',encoding='utf8')
    print(report)
