from e27_57screen import *
from fractions import Fraction
from math import lcm
import gzip,json,sys,time
def exact(B,c):
    E=[]
    for row,y in zip(B,c):
        r={i:Fraction(int(row[i]))for i in np.flatnonzero(row)}
        if r:E.append([r,Fraction(int(y))])
        else:assert y==0
    def pivot(row,i):return (len(row[0]),i)
    steps=[]
    while E:
        p=min(range(len(E)),key=lambda i:len(E[i][0]))
        row,y=E.pop(p)
        j=next(iter(row))
        q=row.pop(j)
        row={k:t/q for k,t in row.items()};y/=q
        steps.append((j,row,y))
        for i in reversed(range(len(E))):
            r,b=E[i]
            if j not in r:continue
            z=r.pop(j)
            for k,v in row.items():
                vnew=r.get(k,0)-z*v
                if vnew:r[k]=vnew
                else:r.pop(k,None)
            E[i][1]-=y*z
            if not r:
                assert E[i][1]==0
                del E[i]
    sol={}
    for j,row,y in reversed(steps):
        sol[j]=y-sum(v*sol.get(k,0)for k,v in row.items())
    return [sol.get(j,Fraction(0))for j in range(B.shape[1])]

def verify(C,v,active,a,l):
    if l<=0 or min(a)<=0:return False
    if max(max(abs(int(u)) for u in v)*l,len(active)*110*max(a))<2**60:
        return np.all(np.array(a,dtype=np.int64)@C[active]+v*l==0)
    return np.all(np.array(a,dtype=object)@C[active]+v.astype(object)*l==0)
def certify(C,v,rows,sol,stats):
    active=[int(i)for i,x in zip(rows,sol)if x>1e-9]
    if not active:return None
    xs=[Fraction(float(x)).limit_denominator(1000000)for x in sol if x>1e-9]
    l=lcm(*(x.denominator for x in xs))
    if l<10**13:
        a=[int(x*l)for x in xs]
        if verify(C,v,active,a,l):return [l,*[z for i,x in zip(active,a)for z in(i,x)]]
    stats['exact']+=1
    try:xs=exact(C[active].T,-v)
    except AssertionError:return None
    if min(xs)<0:return None
    l=lcm(*(x.denominator for x in xs))
    pairs=[(i,int(x*l))for i,x in zip(active,xs)if x]
    active,a=zip(*pairs)
    assert verify(C,v,list(active),list(a),l)
    return [l,*[z for i,x in pairs for z in(i,x)]]
def build(h,alpha):
    clock=time.monotonic()
    X=CB(h)
    groups=poly(h,alpha)
    n=sum(map(len,groups.values()))
    print('new',h,alpha,n,len(groups),flush=True)
    fail=[];T={};stats=Counter()
    for bits,test in sorted(groups.items()):
        C=cond(bits)
        run=lpr(C,X)
        for p,v in sorted(test):
            val,lp,rows=run(v)
            if val>1e-6:fail.append((p,'infeas'));continue
            sol=certify(C,v,rows,lp.getSolution().row_dual,stats)
            if not sol:
                stats['retry']+=1
                for i in range(5):
                    r=linprog(np.random.default_rng(i).uniform(.8,1.2,len(rows)),A_eq=csr_matrix(C[rows].T),b_eq=-v,method='highs-ds')
                    if not r.success:continue
                    sol=certify(C,v,rows,r.x,stats)
                    if sol:break
            if not sol:fail.append((p,'rat'));continue
            T[','.join(map(str,p))]=sol
        print(h,bits,len(T),len(fail),stats,'%.1f'%(time.monotonic()-clock),flush=True)
    print('total',h,len(T),len(fail),fail[:30],max(t[0]for t in T.values()),sum(len(t)//2 for t in T.values()),flush=True)
    data=json.dumps(T,separators=(',',':')).encode()
    import os
    os.makedirs('work', exist_ok=True)
    with open('work/e27_57dual'+str(h)+'.gz','wb')as f:f.write(gzip.compress(data,compresslevel=6,mtime=0))
if __name__=='__main__':
    for a in map(int,sys.argv[1:]):build(a,2 if a<=2 else 6)
