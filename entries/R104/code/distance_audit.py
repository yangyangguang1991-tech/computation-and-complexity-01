"""Audit projected examples independently of the field and of the four-error enumerator."""
from pathlib import Path
from itertools import combinations,product
from math import comb
import json
ROOT=Path(__file__).resolve().parent
def basis(vec):
    rows={}
    for x in vec:
        while x:
            b=x&-x
            if b in rows:x^=rows[b]
            else:rows[b]=x;break
    return rows
def words(G):
    W={0:()}
    for i,T in enumerate(G):
        for t,x in enumerate(T):
            W[x]=((i,t+1),)
            for j in range(i):
                for u,y in enumerate(G[j]):
                    W[x^y]=((j,u+1),(i,t+1))
    assert len(W)==sum(comb(len(G),j)*len(G[0])**j for j in range(3))
    return W
def audit(case):
    p,m,full,C=(case[k] for k in ('p','m','full','groups'))
    L=4*m
    t=3 if full else 1
    G=[tuple(row) for j in range(0,len(C),t) for row in zip(*C[j:j+t])]
    assert p==len(G) and (not full or all(x^z==y for x,z,y in G))
    log=[list(map(int,line.split())) for line in (ROOT/f'distance_cover_{p}.txt').read_text().splitlines()]
    pivots=[]
    for r,n,tag,offset in log:
        assert r==L+8-len(pivots) and len(basis(x for T in G for x in T))==r
        W=words(G)
        if tag<0:
            assert n==1<<r and log[-1]==[r,n,-1,-1]
            break
        hole=(tag<<L)^offset
        # A weight <=4 word splits into two words of weight <=2.
        assert tag>0 and n<1<<r and all(hole^u not in W for u in W)
        k=hole & ((tag&-tag)<<L)
        assert k and not any(k==i for i in pivots)
        pivots.append(k)
        G=[tuple(x^hole if x&k else x for x in col) for col in G]
        del W
    remaining=[1<<i for i in range(L+8) if 1<<i not in pivots]
    def pack(x):return sum(1<<j for j,b in enumerate(remaining) if b&x)
    G=[tuple(pack(x) for x in col) for col in G]
    W=words(G)
    assert len(remaining)==r
    # Recover the binary stabilizer generators as X and Z masks.
    rows=[]
    for i in range(r):
        z=sum(((v[0]>>i)&1)<<j for j,v in enumerate(G))
        x=sum(((v[1]>>i)&1)<<j for j,v in enumerate(G)) if full else 0
        rows.append((x,z))
    for (x,z),(u,v) in combinations(rows,2):assert ((x&v)^(u&z)).bit_count()%2==0
    B=[x+(z<<p) for x,z in rows]
    assert len(basis(B))==r
    def distance_witness():
        for k in range(2,p):
            for i,j in combinations(range(k),2):
                for a,b,c in product(range(t),repeat=3):
                    e=G[i][a]^G[j][b]^G[k][c]
                    if e not in W:continue
                    T=sorted(W[e]+((i,a+1),(j,b+1),(k,c+1)))
                    if len(set(i for i,_ in T))!=5:continue
                    x=sum((v&1)<<i for i,v in T)
                    z=sum((v>>1)<<i for i,v in T)
                    assert all(not ((u&z)^(v&x)).bit_count()%2 for u,v in rows)
                    if len(basis(B+[x+(z<<p)]))>r:return T
    logical=distance_witness()
    assert logical
    assert sum(comb(p,j)*t**j for j in range(4))<1<<r
    return dict(p=p,full=full,rank=r,log=log,word_count=len(W),logical_qubits=p-r,
                logical_weight_five=logical,columns=G)
def run():
    raw=json.loads((ROOT/'distance_raw.json').read_text(encoding='utf8'))
    return dict(passed=True,examples=[audit(c) for c in raw['cores']])
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    result=run()
    print([{k:v for k,v in c.items() if k!='columns'} for c in result['examples']])
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=1)+'\n',encoding='utf8')
