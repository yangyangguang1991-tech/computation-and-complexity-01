"""Independent arithmetic checks of the 500/251 E27 bound. Python 3.10+, standard library.

No imports of the primary verifier or precomputed certificates. The eight-rank
central region uses an exhaustive unquotiented test through two face counts.
The other regions use a tight-digit automaton with no independence shortcuts.
The majorants are checked by exact interpolation from point evaluations.
This file verifies finite inequalities, not the operator proof.
"""
from itertools import product, permutations, combinations_with_replacement
from collections import Counter
from functools import lru_cache
from operator import mul
from math import comb, prod, factorial
import json

K = (292,300,324,348,372,392,412,432,448)
U = (1654984,1672210,1737811,1801025,1862094,1911495)
V = (1673178,1692375,1758767,1822743,1884549,1934545,1983282,2030849,2072112)
L = 100000

def require(truth, evidence):
    if not truth:
        raise ArithmeticError(evidence)

def bernstein(values):
    # Interpolate degree d from values at 0,1,...,d by forward differences.
    # Return the coefficients in the Bernstein basis on [0,1], scaled by d!^2.
    d = len(values)-1
    scale = factorial(d)
    coeff = [0]*(d+1)
    fall = [1]
    for j in range(d+1):
        for q, v in enumerate(fall):
            coeff[q] += values[0]*(scale//factorial(j))*v
        values = [y-x for x,y in zip(values,values[1:])]
        fall = [x-j*y for x,y in zip([0]+fall,fall+[0])]
    return [sum(coeff[i]*comb(j,i)*(scale//comb(d,i)) for i in range(j+1))
            for j in range(d+1)]

def lines():
    tests=0
    for knots,p,q in ((U,8,4),(V,12,6)):
        for a in range(len(knots)-1):
            for start in range(16):
                arr=[[],[],[]]
                for i in range(p+1):
                    j=start+i
                    x=(16-j)*K[a]+j*K[a+1]
                    y=(16-j)*knots[a]+j*knots[a+1]
                    # x, y represent x/16 and y/(16L).
                    # Evaluate 4 y^p - x^q (3-z^2+2 z^4) as an
                    # ordinary polynomial, including points beyond the interval.
                    f=4*y**p*256**4 - 3*x**q*16**(p-q)*L**p*256**4
                    arr[0].append(f)
                    z=512*16-x
                    arr[1].append(f+z*z*(x*x-2*z*z)*x**(q-4)*16**(p-q)*L**p*256**4)
                    z=x-256*16
                    arr[2].append(f+z*z*((16*256)**2-2*z*z)*x**q*16**(p-q-4)*L**p)
                for values in arr:
                    coeff=bernstein(values)
                    require(min(coeff)>=0,(p,a,start,coeff))
                    tests+=len(coeff)
    return tests

def face_canonical(t):
    a,b,c,d=t
    # Replacing the free point x by x xor u, x xor v or x xor u xor v
    # leaves the number of completions for each fixed (u,v) unchanged.
    return min(t,(b,a,d,c),(c,d,a,b),(d,c,b,a))

def central():
    faces=list(product(range(6),repeat=4))
    reps=sorted(set(map(face_canonical,faces)))
    index={t:i for i,t in enumerate(reps)}
    # Each threshold is divisible by four. Suppress the two free low bits.
    bits=[[sum(1<<x for x in range(128) if (x^u)<a//4)
           for u in range(128)] for a in K[:6]]
    hist=Counter()
    for u,v in product(range(128),repeat=2):
        row=bytes((bits[a][0]&bits[b][u]&bits[c][v]&bits[d][u^v]).bit_count()
                  for a,b,c,d in reps)
        hist[row]+=1
    rows=list(hist)
    columns=[bytes(r[i] for r in rows) for i in range(len(reps))]
    gram=[]
    for i,c in enumerate(columns):
        weighted=[x*count for x,count in zip(c,hist.values())]
        gram.append([4**4*sum(map(mul,weighted,y)) for y in columns[:i+1]])
    data=[(index[face_canonical(t)],prod(U[i] for i in t)) for t in faces]
    comparisons=0
    lhs_scale=500*L**8
    for i,a in data:
        for j,b in data:
            z=gram[i][j] if i>=j else gram[j][i]
            require(z*lhs_scale>=251*a*b,(i,j,z))
            comparisons+=1
    # Compare the two distinct counting procedures for every face signature.
    for i,t in enumerate(reps):
        for j,r in enumerate(reps[:i+1]):
            require(count(tuple(K[k] for k in t+r),9)==gram[i][j],(i,j))
    return comparisons,len(reps)*(len(reps)+1)//2

# Each digit of the four free variables gives the eight simultaneous digits.
patterns=[]
for x,u,v,w in product((0,1),repeat=4):
    digit=(x,x^u,x^v,x^u^v,w,w^u,w^v,w^u^v)
    patterns.append(sum(y<<j for j,y in enumerate(digit)))

@lru_cache(None)
def transitions(constrained,ones):
    # Constrained positions have not gone strictly below their upper code yet.
    # A permitted choice remains tight at every zero digit and exactly at the
    # matched one digits. Equal next states carry the number of choices.
    zero=constrained^ones
    return [(tuple(i for i in range(8) if (s>>i)&1),weight)
            for s,weight in Counter(zero | (word&ones)
                    for word in patterns if not (word&zero)).items()]

@lru_cache(85000)
def count(x,nbits):
    if nbits==0:
        return 1
    cap=1<<nbits
    half=cap>>1
    constrained=ones=0
    for i,v in enumerate(x):
        if v<cap:
            constrained |= 1<<i
            if v>half:
                ones |= 1<<i
    if not constrained:
        return cap**4
    answer=0
    for tight,w in transitions(constrained,ones):
        suffix=[half]*8
        for j in tight:
            suffix[j]=1+((x[j]-1)&(half-1))
        answer+=w*count(tuple(suffix),nbits-1)
    return answer

def outer():
    stack=[(c,d,2) for c in range(1,8) for d in range(4,8) if c<=d]
    stats=Counter()
    deepest=0
    while stack:
        c,d,bits=stack.pop()
        h=1<<bits
        deepest=max(deepest,h)
        x=(c,)*4+(d,)*4
        def check(ranks,den):
            return 500*count(tuple(ranks),bits+1)>=251*den
        high=(c+1)**3*(d+1)
        if check(x,high):
            stats["basic"]+=1
            continue
        if h>=64:
            A=73*h//64
            R=7*h//4
            tests=[((min(A,c),)*2+x[2:],min(A,c+1)**2*(c+1)*(d+1))]
            if c+1>A:
                for pair in ((3,7),(6,7)):
                    tests.append((tuple(max(v,R) if i in pair else v
                                        for i,v in enumerate(x)),high))
            if all(check(a,b) for a,b in tests):
                stats["refined"]+=1
                continue
        stats["split"]+=1
        require(h<=16384,(c,d,bits))
        stack.extend((i,j,bits+1) for i in range(2*c,2*c+2)
                     for j in range(2*d,2*d+2) if i<=j)
    return dict(stats),deepest

def middle():
    # All permutations of positions after the three smallest ranks, subject
    # only to vertex 4 being the smallest outside their affine plane.
    perms=[(0,1)+p for p in permutations(range(2,7)) if p[1]==min(p[1:])]
    require(len(perms)==30,len(perms))
    stats=Counter()
    grid=tuple(combinations_with_replacement(range(8),6))
    deepest=0
    # Integer interpolation of V using a common denominator.
    unit=L*240
    line={}
    for x in range(292,449):
        i=next(j for j in range(8) if x<=K[j+1])
        a,b=K[i:i+2]
        y=240*((b-x)*V[i]+(x-a)*V[i+1])
        require(y%(b-a)==0,(x,a,b))
        line[x]=y//(b-a)
    masks=tuple(product((0,1),repeat=6))
    for order in perms:
        t=order[3]
        for mode in (0,1):
            stack=[(tuple(K[i] for i in row),tuple(K[i+1] for i in row),0)
                   for row in grid]
            while stack:
                lo,hi,dep=stack.pop()
                deepest=max(deepest,dep)
                lower=hi[0] if mode else 292
                upper=max(392,lo[5]) if mode else lo[5]
                def lhs(s):
                    z=s+(upper,)
                    return 500*count((lower,)+tuple(z[k] for k in order),9)
                point=list(lo)
                for j in (0,1,t):
                    point[j]=hi[j]
                if lhs(tuple(point))>=251*lower*hi[0]*hi[1]*hi[t]:
                    stats["basis"]+=1
                    continue
                box=(lo,hi)
                for choices in masks:
                    vertex=tuple(box[v][i] for i,v in enumerate(choices))
                    if lhs(vertex)*unit**6<251*lower*prod(line[x] for x in vertex):
                        break
                else:
                    stats["interpolation"]+=1
                    continue
                stats["split"]+=1
                scores=[(b-a)*w for a,b,w in zip(lo,hi,(2,1,1,1,1,2))]
                j=scores.index(max(scores))
                mid=(lo[j]+hi[j])//2
                require(lo[j]<mid<hi[j] and dep<24,(lo,hi,j))
                # Propagate monotone order constraints away from the cut.
                u=list(hi)
                v=list(lo)
                u[j]=v[j]=mid
                for i in reversed(range(j)):
                    u[i]=min(u[i],u[i+1])
                for i in range(j+1,6):
                    v[i]=max(v[i],v[i-1])
                stack.extend([(lo,tuple(u),dep+1),(tuple(v),hi,dep+1)])
    return dict(stats),deepest

def main():
    require(count((43,)*8,6)==1487389,"equal-rank witness")
    data=dict(line_coefficients=lines(),outer=outer(),
              central_and_gram_checks=central(),middle=middle())
    require(data["line_coefficients"]==7152,data)
    require(data["central_and_gram_checks"][0]==6**8,data)
    require(sum(data["middle"][0].values())==106896,data)
    require(sum(data["outer"][0].values())==2629,data)
    print(json.dumps(dict(status="ok",ratio="500/251",**data),
                     sort_keys=True,indent=2))

if __name__=="__main__":
    main()
