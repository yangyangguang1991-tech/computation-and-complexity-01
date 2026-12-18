from time import perf_counter
def hunt(V,k,limit=2000000):
    n=1<<k
    masks=[sum(1<<y for y in range(1,n) if (x&y).bit_count()%2) for x in range(n)]
    visits=0
    def search(A,B):
        nonlocal visits
        visits+=1
        if visits>=limit:raise OverflowError
        if not A:return B
        x=min(A,key=lambda x:A[x].bit_count())
        a=A[x]
        while a:
            b=a&-a
            a-=b
            D={}
            for y,d in A.items():
                if y==x:continue
                if not masks[x^y]&b:d &= masks[x^y]
                if not d:break
                D[y]=d
            else:
                r=search(D,B+[(x,b.bit_length()-1)])
                if r is not None:return r
    try:r=search({x:(1<<n)-2 for x in V},[])
    except OverflowError:return None,visits
    return r or False,visits
if __name__=='__main__':
    for k,v in [(3,8),(4,16),(4,15),(4,14),(4,13),(4,12),(4,11),(4,10),(4,9)]:
        t=perf_counter();print(k,v,hunt(list(range(v)),k,100000),perf_counter()-t,flush=True)
