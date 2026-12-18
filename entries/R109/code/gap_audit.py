"""Audit only the exported matrix and component list. No generator import."""
from pathlib import Path
from math import comb
import json,hashlib
import numpy as np
here=Path(__file__).resolve().parent
def weight_ball(n):return sum(3**i*comb(n,i) for i in range(4))
def rank(rows):
    B={}
    for y in rows:
        while y and y.bit_length() in B:y^=B[y.bit_length()]
        if y:B[y.bit_length()]=y
    return len(B)
def distributions(components):
    # Tabulate the image of the radius-three ball modulo the edge space,
    # via the minimum cost in each coset of each component.
    total=[1,0,0,0]
    for typ,L in components:
        s=len(L)+int(typ!='C')
        # Inside a component, quotient by the pivot X of every edge.
        def reduce_label(x):
            for i in range(len(L)):
                if x>>i&1:x^=(1<<i)|(1<<(s+(i+1)%s))
            return x
        D={0:0}
        for i in range(s):
            q=[reduce_label(t<<i) for t in [1,1<<s,1+(1<<s)]]
            for x,c in list(D.items()):
                if c<3:
                    for a in q:D[x^a]=min(c+1,D.get(x^a,4))
        local=[sum(t==k for t in D.values()) for k in range(4)]
        total=[sum(total[i]*local[k-i] for i in range(k+1)) for k in range(4)]
    return total
def physical_tags(columns):
    n=len(columns)
    out=np.empty(weight_ball(n),dtype=np.uint64)
    # Append all labels with the new site as largest occupied index.
    out[0]=0;last=1
    low=np.empty(1+3*n+9*comb(n,2),dtype=np.uint64)
    low[0]=0;l=1
    for i,letters in enumerate(columns):
        y=np.asarray(letters,dtype=np.uint64)
        np.bitwise_xor(y[:,None],low[None,:l],out=out[last:last+3*l].reshape(3,l))
        last+=3*l
        singles=np.asarray([0]+[z for v in columns[:i] for z in v],dtype=np.uint64)
        k=len(singles)
        np.bitwise_xor(y[:,None],singles[None,:],out=low[l:l+3*k].reshape(3,k))
        l+=3*k
    assert last==len(out) and l==len(low)
    out.sort()
    return 1+int(np.count_nonzero(out[1:]!=out[:-1]))
def dp_step(dp,typ,L):
    # Every nonempty edge subset counts, including a nonempty zero.
    size=len(L)+(typ!='C')
    component=[set() for i in range(7)]
    for a in range(1,1<<len(L)):
        t=0;used=0
        for i,v in enumerate(L):
            if a>>i&1:t^=v;used|=(1<<i)|(1<<((i+1)%size))
        if used.bit_count()<=6:component[used.bit_count()].add(t)
    for i in range(6,0,-1):
        for j in range(1,i+1):
            if component[j] and dp[i-j]:
                dp[i].update(a^b for a in component[j] for b in dp[i-j])
def main():
    if not __debug__:raise SystemExit('assertions required')
    file=here/'gap_matrix.json'
    obj=json.loads(file.read_bytes())
    n=obj['n'];C=[int(x,16) for x in obj['rows']]
    assert n==1024 and len(C)==rank(C)==375 and all(0<x<1<<(2*n) for x in C)
    A=(1<<n)-1;X=[v&A for v in C];Z=[v>>n for v in C]
    for i in range(375):
        for j in range(i):assert ((X[i]&Z[j]).bit_count()+(X[j]&Z[i]).bit_count())%2==0
    def cols(B):return [sum(((r>>i)&1)<<j for j,r in enumerate(B)) for i in range(n)]
    sx,sz=cols(Z),cols(X)
    pos=0;stats=[];dp=[{0}]+[set() for i in range(6)]
    assert len(obj['layout'])==7
    for j,block in enumerate(obj['layout']):
        start=pos;assert block['start']==start
        for typ,L in block['graph']:
            assert (typ,len(L)) in [('C',12),('C',3),('P',2),('I',0)]
            s=len(L)+int(typ!='C')
            for a,w in enumerate(L):
                assert sx[pos+a]^sz[pos+(a+1)%s]==w<<364
            dp_step(dp,typ,L)
            pos+=s
        assert pos==block['stop']
        def tag(y):
            t=y%2**364
            assert not (t&~(((1<<52)-1)<<(52*j)))
            return t>>(52*j)
        cols3=[(tag(x),tag(z),tag(x^z)) for x,z in zip(sx[start:pos],sz[start:pos])]
        counts=distributions(block['graph'])
        unique=physical_tags(cols3)
        print(j,pos-start,weight_ball(pos-start),counts,unique,flush=True)
        assert unique==sum(counts),(j,unique,sum(counts))
        stats.append(dict(sites=pos-start,labels=weight_ball(pos-start),cosets=counts,distinct_tags=unique))
    assert pos==n and all(0 not in x for x in dp[1:])
    assert not dp[1] and dp[2]==set(range(1029,2048))
    report=dict(matrix_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),rank=rank(C),logical=n-rank(C),
        pairs=comb(len(C),2),tested=sum(t['labels'] for t in stats),blocks=stats,
        reached_by_weight=[len(x) for x in dp],hits=len(dp[1]|dp[2]),holes_in_half=sorted(set(range(1024,2048))-dp[2]),
        minimum_detected_distance_at_least=7)
    print(report)
    Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':main()
