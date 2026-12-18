from itertools import combinations
def test(S,k=4):
    n=1<<k
    masks=[sum(1<<y for y in range(1,n) if (x&y).bit_count()%2)for x in range(n)]
    visits=0
    def search(A,B):
        nonlocal visits
        visits+=1
        if not A:return B
        x=min(A,key=lambda x:A[x].bit_count())
        a=A[x]
        while a:
            b=a&-a
            a-=b
            D={}
            for y,d in A.items():
                if y==x:continue
                if not masks[y]&b:d &= masks[x]
                if not d:break
                D[y]=d
            else:
                r=search(D,B+[(x,b.bit_length()-1)])
                if r is not None:return r
    r=search({x:((1<<n)-2)^masks[x] for x in S},[])
    return r or False,visits
if __name__=='__main__':
    F=[1,2,3]
    lines=[F,[4,8,12],[5,10,15],[6,11,13],[7,9,14]]
    for n in range(2,6):
        S=sum(lines[:n],[])
        for hole in [0]+S[:1]:
            print(n,hole,test([x for x in S if x!=hole]))
    for h in range(1,9):
        all_sets=0
        fail=0
        res={}
        for holes in combinations(range(1,16),h):
            a,b=test([x for x in range(1,16)if x not in holes])
            all_sets+=1
            if a:fail+=1
            if bool(a) not in res:res[bool(a)]=(holes,b)
        print(h,all_sets,fail,res,flush=True)
