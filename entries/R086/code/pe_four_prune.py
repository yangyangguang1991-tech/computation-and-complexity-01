from pathlib import Path
from fractions import Fraction as F
from runpy import run_path
import json

note = Path(__file__).resolve().with_name("pe_four_closure_note.md")
ns = run_path(str(note.with_name("pe_four_twopairs.py")))
I, Q = ns["I"], ns["SCALE"]
axes, ell, m = ns["axes"], ns["ell"], ns["m"]
vec, dot, cross = ns["vec"], ns["dot"], ns["cross"]
scale, unit, plus, minus = ns["scale"], ns["unit"], ns["plus"], ns["minus"]
check = ns["check"]
ns["check_data"]()
ns["check_segments"](1)
ns["check_segments"](-1)
raw = note.read_text(encoding="utf-8")
data = json.loads(raw.split("\n```json\n")[1].split("\n```")[0])

def dec(t):
    return I(F(t,10**5))

def coeff(t):
    return I(F(t,10**11))

def aff(h,u):
    return h[0]+dot(h[1:],u)

def pos(q):
    return I(max(q.lo,0),max(q.hi,0))

def penalty(f,h):
    return f*h-pos(f)*pos(h)

def targets(g):
    i,j = list(ns["combinations"](range(4),2))[(g%12)//2]
    a = scale((-1)**(g%2),unit(cross(axes[i],axes[j])))
    orient = 1 if g<12 else -1
    def end(k):
        return plus(scale(ell[k],a), scale(orient*m[k],cross(a,axes[k])))
    return a,end(i),end(j)

G = [targets(k) for k in range(24)]

def point(g,t):
    a,b,c = G[g]
    v = plus(scale(1-dec(t),b),scale(dec(t),c))
    return (a,v) if g<12 else (v,a)

def covering(rows,L,R):
    b=L
    for u,v,_,_ in rows:
        check(L<=u<=v<=R and u==b,"interval partition")
        b=v
    check(b==R,"incomplete partition")

stats = [0,0,0,Q]
def certify(idx,g,live,bounds,retain):
    label,rows = data[idx]
    check(label==g and g in live and g<12,"representative")
    L,R = bounds
    check(L<R,"chord")
    if retain is None:
        covering(rows,L,R)
    elif retain=="half":
        check((L,R)==(0,100000) and g in (0,10),"symmetry")
        covering(rows,L,50000)
    else:
        a,b = retain
        check(L<a<b<R,"new interval")
        covering([z for z in rows if z[1]<=a],L,a)
        covering([z for z in rows if z[0]>=b],b,R)
    A,Y = point(g,L)
    _,Z = point(g,R)
    others=[point(k,t) for k in live if k!=g for t in bounds]
    for l,r,w,terms in rows:
        stats[0]+=1
        check(len(w)==9,"matrix size")
        w=list(map(coeff,w))
        extra=[I(0) for _ in others]
        for line in terms:
            stats[1]+=1
            check(len(line)==9 and line[0]>=0,"coefficient")
            v=list(map(coeff,line))
            f,h=v[1:5],v[5:]
            check(min(aff(f,A).lo,aff(h,Y).lo,aff(h,Z).lo)>0,"sign on chord")
            for i,(x,y) in enumerate(others):
                extra[i]+=v[0]*penalty(aff(f,x),aff(h,y))
        for t in (l,r):
            _,B=point(g,t)
            for i,(x,y) in enumerate(others):
                d=[a*b for a in minus(x,A) for b in minus(y,B)]
                margin=dot(w,d)+extra[i]
                check(margin.lo>I("0.0000001").hi,"margin")
                stats[2]+=1
                stats[3]=min(stats[3],margin.lo)

O0={0,1,12,13}
O10={10,11,22,23}
O2={2,3,8,9,16,17,18,19}
O4={4,5,6,7,14,15,20,21}
all_ids=O0|O10|O2|O4
check(all_ids==set(range(24)),"orbit partition")
bounds=(0,100000)
certify(0,10,all_ids,bounds,"half")
certify(1,0,all_ids-O10,bounds,"half")
i=2
for nxt in [(39800,59800),(44300,55300),(46800,52800),(48150,51450),
            (48900,50700),(49300,50300),(49520,50080),(49640,49960),
            (49710,49890),(49730,49870),(49750,49850),(49761,49839),
            (49772,49828)]:
    for g in (2,4):
        certify(i,g,O2|O4,bounds,nxt)
        i+=1
    bounds=nxt
certify(i,4,O2|O4,bounds,None)
check(i+1==len(data),"record count")
for k in O2:
    for t in bounds:
        x,y=point(k,t)
        check((x[0]*y[0]).lo>I(".14").hi,"final root witness")
check(stats[:3]==[77,528,4988],"coverage")
print("rows, tests, inequalities, lower margin",*stats[:3],F(stats[3],Q))
print("All closure checks passed.")
