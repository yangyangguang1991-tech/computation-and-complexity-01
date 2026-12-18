"""Independent determinant differentiation and exact forbidden-set path counts.

The Bernstein/Fourier verifier and the visited-mask program are not imported.
Every numeric assertion is an integer or rational inequality.
"""
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json

S=10**24
Z=(0,0)
ONE=(S,S)


def check(ok, msg):
    if not ok: raise ArithmeticError(msg)


def ceil(n,d):
    return -((-n)//d)


def iv(lo,hi=None):
    a=Fraction(lo)*S
    b=Fraction(lo if hi is None else hi)*S
    return a.numerator//a.denominator,ceil(b.numerator,b.denominator)


def add(a,b):
    return a[0]+b[0],a[1]+b[1]


def neg(a):
    return -a[1],-a[0]


def mul(a,b):
    p=[x*y for x in a for y in b]
    return min(p)//S,ceil(max(p),S)


def times(a,n):
    return (n*a[0],n*a[1]) if n>=0 else (n*a[1],n*a[0])


def div(a,n):
    return a[0]//n,ceil(a[1],n)


def sqrt(a):
    return isqrt(a[0]*S),1+isqrt(a[1]*S)


def fmt(a,d=8):
    unit=10**(24-d)
    def show(n):
        return ('-' if n<0 else '')+str(abs(n)//10**d)+'.'+str(abs(n)%10**d).zfill(d)
    return [show(a[0]//unit),show(ceil(a[1],unit))]


class Jet:
    """Truncated derivatives in order value, c, s, t, ss, st, tt."""
    def __init__(self,v,dc=Z,ds=Z,dt=Z,dss=Z,dst=Z,dtt=Z):
        self.a=(v,dc,ds,dt,dss,dst,dtt)

    def __add__(self,b):
        return Jet(*(add(x,y) for x,y in zip(self.a,b.a)))

    def __neg__(self):
        return Jet(*(neg(x) for x in self.a))

    def __sub__(self,b):
        return self+-b

    def __mul__(self,b):
        a=self.a; b=b.a
        result=[mul(a[0],b[0])]
        result.extend(add(mul(a[i],b[0]),mul(a[0],b[i])) for i in (1,2,3,4,5,6))
        result[4]=add(result[4],times(mul(a[2],b[2]),2))
        result[5]=add(result[5],add(mul(a[2],b[3]),mul(a[3],b[2])))
        result[6]=add(result[6],times(mul(a[3],b[3]),2))
        return Jet(*result)


def determinant(matrix):
    # Expand by row over column subsets; the sign counts inversions so far.
    n=len(matrix)
    dp={0:Jet(ONE)}
    for row in matrix:
        nxt={}
        for mask,value in dp.items():
            for j,col in enumerate(row):
                if mask&(1<<j): continue
                dest=mask|(1<<j)
                term=value*col
                if (mask>>(j+1)).bit_count()%2: term=-term
                nxt[dest]=nxt[dest]+term if dest in nxt else term
        dp=nxt
    return dp[(1<<n)-1]


def taboo(base,s,t):
    a=[Jet(add(base[0],s),ds=ONE),Jet(base[1]),Jet(add(base[2],neg(s)),ds=neg(ONE))]
    b=[Jet(add(base[0],t),dt=ONE),Jet(base[1]),Jet(add(base[2],neg(t)),dt=neg(ONE))]
    return [[a[(j%3-i%3)%3]*b[(j//3-i//3)%3] for j in range(1,9)] for i in range(1,9)]


def charjet(b,c):
    return determinant([[(Jet(c,dc=ONE) if i==j else Jet(Z))-x
                         for j,x in enumerate(row)] for i,row in enumerate(b)])


def local_check():
    record=json.loads((Path(__file__).parent/'kernel_nonreversible_checks.json').read_text('utf8'))
    rt=iv(*record['t_interval']); ru=iv(*record['u_interval']); root=iv(*record['c_interval'])
    shift=sqrt(div(ru,3))
    d0=div(add(ONE,times(rt,2)),3)
    centre=div(add(ONE,neg(rt)),3)
    base=[d0,add(centre,shift),add(centre,neg(shift))]
    size=iv('.0001')[0]; big=taboo(base,(0,size),(0,size))
    weights=[188702,641346,169952]
    trial=[[weights[(j%3-i%3)%3]*weights[(j//3-i//3)%3] for j in range(1,9)] for i in range(1,9)]
    vector=[1]*8
    for _ in range(60):
        vector=[sum(x*y for x,y in zip(row,vector)) for row in trial]
    lo=min(sum(z.a[0][0]*v for z,v in zip(row,vector))//vector[i] for i,row in enumerate(big))
    hi=max(ceil(sum(z.a[0][1]*v for z,v in zip(row,vector)),vector[i]) for i,row in enumerate(big))
    check(lo<hi and iv('.876')[0]<lo<hi<iv('.879')[1],'uniform Collatz bracket')
    dc=charjet(big,(lo,hi)).a[1]
    check(dc[0]>0 and dc[1]<iv('1.5')[1],'determinant strictly increasing')
    # Check the full perturbation square, dividing intervals if dependency widens a bound.
    stack=[(0,size,0,size,0)]
    leaves=[]
    while stack:
        sl,sh,tl,th,depth=stack.pop()
        vals=charjet(taboo(base,(sl,sh),(tl,th)),root).a
        a,m,b=vals[4:7]
        lower=min(a[0],b[0])
        mixed=max(-m[0],m[1])
        # Taylor lower coefficient lower/2 - |mixed|/8 must exceed Dc/100.
        if lower>0 and 100*(4*lower-mixed)>8*dc[1]:
            leaves.append((lower,mixed))
            continue
        check(depth<12,'determinant Taylor test')
        if sh-sl>=th-tl:
            mid=(sl+sh)//2
            stack.extend([(sl,mid,tl,th,depth+1),(mid,sh,tl,th,depth+1)])
        else:
            mid=(tl+th)//2
            stack.extend([(sl,sh,tl,mid,depth+1),(sl,sh,mid,th,depth+1)])
    # Common constants, as required when integrating across different subrectangles.
    a=min(x for x,_ in leaves); m=max(y for _,y in leaves)
    check(100*(4*a-m)>8*dc[1],'global combined determinant coefficients')
    return dict(perron_bracket=fmt((lo,hi)),det_c=fmt(dc),leaves=len(leaves),
                pure_second_lower=fmt((a,a))[0],mixed_abs_upper=fmt((m,m))[1])


def translated(mask,x,y):
    seen=0
    for j in range(9):
        if mask & (1<<j):
            k=(j%3+x)%3+3*((j//3+y)%3)
            seen|=1<<k
    return seen


def finite(increments,limit=180):
    # For each forbidden set count surviving paths from every allowed initial state.
    degree=len(increments)
    missed=[0]*(limit+1)
    seen=set()
    orbits=0
    for mask in range(1,512):
        if mask in seen: continue
        orbit={translated(mask,x,y) for x in range(3) for y in range(3)}
        seen.update(orbit); orbits+=1
        states=[j for j in range(9) if not mask&(1<<j)]
        destinations=[[(i%3+1)%3+3*((i//3+y)%3) for y in increments] for i in range(9)]
        weight=len(orbit)*(1 if mask.bit_count()%2 else -1)
        ways=[int(i in states) for i in range(9)]
        for n in range(1,limit+1):
            missed[n]+=weight*sum(ways)
            ways=[sum(ways[k] for k in destinations[i]) if i in states else 0 for i in range(9)]
    check(len(seen)==511,'all taboo sets')
    digest=sha256(); q={}; counts=[]; prev=(Fraction(0),Fraction(0))
    m=10**6
    for n in range(1,limit+1):
        den=degree**(n-1)
        check(missed[n]%9==0,'translation averaging')
        fail=Fraction(missed[n],9*den)
        good=den-missed[n]//9
        counts.append(str(good))
        digest.update(f'{n} {good} {den}\n'.encode('ascii'))
        if m*fail>4:
            cur=(Fraction(0),Fraction(1,21)) # exp(-4)<1/21.
        else:
            term=Fraction(1); total=term
            for k in range(1,36):
                term=term*fail*(m-k+1)/k
                total+=(-1 if k%2 else 1)*term
                if k==34: upper=total
            cur=(total,upper)
        for label in ('1/20','1/2','19/20'):
            t=Fraction(label)
            if label not in q and prev[1]<t<=cur[0]: q[label]=n
        prev=cur
    check(len(q)==3,'three quantiles')
    return dict(integer_path_sequence_sha256=digest.hexdigest(),good_path_counts=counts,
                quantiles=q,translation_orbits=orbits)


if __name__=='__main__':
    print(json.dumps(dict(local=local_check(),fair_clock=finite([0,1]),
                          iid_partner_clock=finite([0,1,2])),sort_keys=True,indent=2))
