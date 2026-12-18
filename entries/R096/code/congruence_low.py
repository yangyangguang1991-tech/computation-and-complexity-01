import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from parity_weak import *
def check(N,d,k):
    rest=[F(1)]*(N+1)
    aa=[]
    ee=[]
    last=0
    for l in range(min(d-2,k-1)+1):
        M=N-l
        p=value(M,d-l,k-l)
        a=rest[M]/p[M]**2
        aa.append(a)
        last=a-last
        ee.append(last)
        rest=[(rest[t]-a*p[t]**2)/(M**2-t*t) for t in range(M)]
    return aa,ee
if __name__=='__main__':
    top={}
    bad=[]
    limit=int(sys.argv[1])
    for N in range(3,limit+1):
        for d in range(3,N+1):
            for k in range(2,N+1):
                a,e=check(N,d,k)
                if min(e)<=0:bad.append((N,d,k,e))
                for l in range(1,len(a)):
                    key=k-l
                    top[key]=min(top.get(key,(F(10**10),)),(a[l]/a[l-1],N,d,k,l))
    print('bad',len(bad))
    for k,a in sorted(top.items()):print(k,float(a[0]),a[1:])
