"""Independent construction of strength-three arrays via F_(p^2) and inversion.
Use Python >=3.10, no extra packages.  Run without arguments to audit examples.
Optional: python verify_quaternary_cover.py --csv 3 > rows.csv
For every prime p used below the generator visits all p^4+p^2+1 columns.
"""
import argparse, csv, json, sys
from itertools import combinations, product
from math import comb
assert __debug__

def build(p,export=False):
    # Irreducible z^2+B z+A over F_p. Encode u+vz as u+p*v.
    Q=p*p
    A,B=next((a,b) for a,b in product(range(p),repeat=2)
             if all((t*t+b*t+a)%p for t in range(p)))
    def plus(x,y):return (x%p+y%p)%p+p*((x//p+y//p)%p)
    def times(x,y):
        v,u=divmod(x,p);w,t=divmod(y,p)
        return (u*t-A*v*w)%p+p*((u*w+t*v-B*v*w)%p)
    s=[[plus(x,y) for y in range(Q)] for x in range(Q)]
    h=[[times(x,y) for y in range(Q)] for x in range(Q)]
    neg=[r.index(0) for r in s]; inv=[0]+[r.index(1) for r in h[1:]]
    # Cubic T^3+c T+d. Exhaustion of roots is an irreducibility test.
    c,d=next((c,d) for c,d in product(range(Q),range(1,Q))
             if all(s[h[s[h[t][t]][c]][t]][d] for t in range(Q)))
    def multiply(a,b):
        r=[0]*5
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                r[i+j]=s[r[i+j]][h[x][y]]
        for j in [4,3]:
            r[j-2]=s[r[j-2]][h[neg[c]][r[j]]]
            r[j-3]=s[r[j-3]][h[neg[d]][r[j]]]
        return tuple(r[:3])
    def reciprocal(a):
        b=(1,0,0);z=a;n=Q**3-2
        while n:
            if n&1:b=multiply(b,z)
            z=multiply(z,z);n//=2
        assert multiply(a,b)==(1,0,0)
        return tuple(h[inv[next(x for x in b if x)]][x] for x in b)
    X=[(1,u,v) for u,v in product(range(Q),repeat=2)]+[(0,1,u) for u in range(Q)]+[(0,0,1)]
    Y=list(map(reciprocal,X))
    assert sorted(Y)==sorted(X)
    def at(a,j):
        def evaluate(x):
            v,u=divmod(x,p)
            return v if j==2 else (u+j*v)%p
        w=(a[0],evaluate(a[1]),evaluate(a[2]))
        return w if any(w) else (0,0,1)
    V=[[at(a,j) for a in plane] for plane in [X,Y] for j in range(3)]
    k=len(X)
    assert all([a[0] for a in V[b]]==[a[0] for a in V[b+i]] for b in (0,3) for i in [1,2])
    def rows():
        for t,H in enumerate(V):
            for a,b,c0 in product(range(p),repeat=3):
                if b==c0==0 and (t%3!=0 or (t==3 and a==0)):
                    continue
                yield bytes((a*x+b*y+c0*z)%p for x,y,z in H)
    result=dict(p=p,extension=[A,B,1],cubic=[d,c,0,1],columns=k,
                rows=6*(p**3-p)+2*p-1,inversions=k)
    if export:
        out=csv.writer(sys.stdout,lineterminator='\n')
        for row in rows():out.writerow(row)
        return
    if p<=3:
        mat=list(rows())
        assert len(mat)==result['rows'] and all(len(v)==k for v in mat)
        n=0
        for i,j,l in combinations(range(k),3):
            # Direct full-array test, independent of every determinant calculation.
            assert len({(z[i],z[j],z[l]) for z in mat})==p**3
            n+=1
        assert n==comb(k,3)
        result.update(all_triples=n,interactions=n*p**3)
    else:
        # For larger fields check generation of a full set of column vectors,
        # then inspect predetermined triples, without claiming full enumeration.
        def det(a,b,c):
            return (a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]))%p
        ids=sorted(set(range(16))|set(range(k-16,k))|{i*k//16 for i in range(16)})
        count=0
        for i,j,l in combinations(ids,3):
            assert any(det(H[i],H[j],H[l]) for H in V)
            count+=1
        result['sampled_triples']=count
    return result

def main():
    arg=argparse.ArgumentParser()
    primes=[2,3,5,7,11,13]
    arg.add_argument('--csv',choices=primes,type=int)
    p=arg.parse_args().csv
    if p is not None:
        build(p,True)
        return
    results=[build(v) for v in primes]
    record=[]
    for q in (11,13,16,17,19,23,25):
        ca=6*(q**3-q)+2*q-1
        old=7*(q**3-1)+1
        short=7*(q**3-q)+q
        assert ca<short<old
        record.append(dict(q=q,capacity=q**4+q**2+1,ours=ca,
                           original_q4_plus1=old,original_q4=short))
    print(json.dumps(dict(status="ok",examples=results,table_one=record),indent=2))
if __name__=="__main__":main()
