"""Certificate of every scale and the isolated deficit. Standard Python only.
The masks used here include bit 0, which is identically zero.
"""
from itertools import combinations
from pathlib import Path
import json
def parity(a):return a.bit_count()%2
def basis(d):return [1<<i for i in range(d)]
def expand(ids):
    xs=[0]
    for g in ids:xs+=[x^g for x in xs]
    return xs
def total_rank(ids):
    table={}
    for x in ids:
        while x:
            k=x.bit_length()
            if k in table:x^=table[k]
            else:table[k]=x;break
    return len(table)
def row(cols,z):
    return sum(parity(x&z)<<i for i,x in enumerate(cols))
def project(cols,directions):
    return [sum(parity(x&d)<<i for i,d in enumerate(directions)) for x in cols]
def check(cols,d):
    assert cols[0]==0 and len(set(cols))==len(cols)
    values={a^b for a in cols for b in cols}
    assert len(values)==1<<d and max(values)<1<<d
    return len(values)
def top(t):
    n=1<<t
    cols=[]
    vectors=[0,0,0]
    for x in range(n//4):
        for z in range(4):
            i,j=z%2,z//2
            a,b=int(x==2),int(x==3)
            if x==0 and i!=j:continue
            for h in ([0,1] if not x else [a*i^b*j]):
                W=[h,h,h] if not x else [i,a*i^j,i^(1-b)*j]
                for k,w in enumerate(W):vectors[k]|=w<<len(cols)
                cols.append(x*4+z+h*n)
    assert len(cols)==n
    assert check(cols,t+1)==2*n
    K=[row(cols,y) for y in basis(t)]
    R=row(cols,n)
    assert vectors[0]^vectors[1]^vectors[2]==R
    assert total_rank(K+[R]+vectors)==t+3
    assert all(total_rank(K+[R,z])==t+2 for z in vectors)
    blocks=[expand(K+[R])]
    for i in range(3):
        idx=[0,1,0][i]
        generators=K[:idx]+K[idx+1:]+[vectors[i]]
        newcols=[sum(((g>>j)&1)<<k for k,g in enumerate(generators)) for j in range(n)]
        assert check(newcols,t)==n
        for bit in [0,1]:
            base=vectors[(i+1)%3]^(bit*K[idx])
            blocks.append([x^base for x in expand(generators)])
    assert len(set(sum(blocks,[])))==8*n
    assert sorted(sum(blocks,[]))==sorted(expand(K+[R]+vectors[:2]))
    return blocks
# Affine classes of the 16 points, as (offset, basis).
presets=[
    [(a,[1]) for a in range(0,16,2)],
    [(0,[2,4]),(1,[2,4])]+[(a,[1]) for a in range(8,16,2)],
    [(0,[2,4]),(1,[2,8]),(5,[2,13]),(12,[1]),(14,[1])],
    [(a,[2,4]) for a in [0,1,8,9]]]
def scale(t,j):
    n=1<<t
    B=n<<j
    nx,ny=n//4,2<<j
    h=nx*ny
    assert h==B//2
    tags={x:13 for x in range(1,nx)}
    for y in range(ny):tags[y*nx]=(7 if y==0 else 11 if y==1 else 3)
    tags[1+nx]=15
    assert len(tags)<=n//2
    for x in range(h):
        if len(tags)==n//2:break
        if x not in tags:tags[x]=13
    cols=[a+bit*h*d for bit in range(2) for a,d in sorted(tags.items())]
    assert len(cols)==n
    ranks=[]
    for dirs in ([1],[2,4],[2,8],[2,13]):
        src=basis(t+j-1)+[h*d for d in dirs]
        ranks.append(check(project(cols,src),len(src)))
    assert ranks==[B,2*B,2*B,2*B]
    G=[row(cols,x) for x in basis(t+j+3)]
    assert total_rank(G)==len(G)
    assert row(cols,h)==(1<<n)-(1<<(n//2))
    return cols,G
def allparts(t,j):
    cols,G=scale(t,j)
    h=(1<<(t+j-1))
    rs=[[row(cols,x+y*h) for x in range(h)] for y in range(16)]
    out=[]
    for template in presets:
        blocks=[sum((rs[base^v] for v in expand(gens)),[]) for base,gens in template]
        assert sorted(sum(blocks,[]))==sorted(expand(G))
        out.append(blocks)
    return out
def run():
    results=[]
    data={}
    for t in range(4,10):
        n=1<<t
        seven=top(t)
        dims=[]
        prev=[]
        for j in range(t-2):
            cols,G=scale(t,j)
            if j:
                s=total_rank(G+prev)
                assert s<=len(G)+len(prev)-1 and s<n-1
                dims.append(s)
            prev=G
        results.append(dict(t=t,n=n,scales=t-2,adjacent_ranks=dims,seven_sizes=list(map(len,seven))))
        if t==4:
            data['seven']=seven
            for j in range(2):data['scale'+str(j)]=allparts(t,j)
    return dict(passed=True,verified=results,seed=data)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    obj=run()
    print(obj['verified'])
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
