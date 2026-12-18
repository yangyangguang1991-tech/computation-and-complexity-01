"""Construct binary Pauli checks. Integer bits 0..1023 are X, upper bits Z."""
import json,sys,random
from pathlib import Path
from functools import reduce
from operator import xor
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import gap_templates as T
n=1024
def sp(x,y):return (((x>>n)&y)^((y>>n)&x)).bit_count()&1
def project(u,pairs):
    for g,h in pairs:u^=sp(u,g)*h^sp(u,h)*g
    return u
def frame(B,rng):
    pairs=[]
    def vector():
        s=rng.getrandbits(len(B))
        return project(reduce(xor,(b for i,b in enumerate(B) if s>>i&1),0),pairs)
    while len(pairs)<60:
        g=vector()
        for _ in range(32):
            h=vector()
            if sp(g,h):
                pairs.append((g,h));break
    return pairs
def make(seed):
    rng=random.Random(seed)
    graph=T.template(11,5)
    T.check(11,5,graph)
    assert all(t=='C' and len(w)==12 for t,w in graph[:84])
    graph.append(('I',[]))
    rows=[0]*11;offset=0;spare=[];tags=[];layout=[]
    for j in range(7):
        block=graph[12*j:12*j+12 if j<6 else None]
        B=[];start=offset
        for typ,W in block:
            size=len(W)+(typ!='C')
            for k,w in enumerate(W):
                i=offset+k;z=offset+(k+1)%size
                B.append((1<<(n+i))^(1<<z))
                for a in range(11):rows[a]^=((w>>a)&1)<<(n+i)
            if typ!='C':B.extend([1<<(n+offset+size-1),1<<offset])
            offset+=size
        pairs=frame(B,rng)
        tags+=pairs[:52];spare+=pairs[52:]
        layout.append(dict(start=start,stop=offset,graph=block))
    assert offset==n
    spare=spare[:11]
    raw=[project(project(r,tags),spare) for r in rows]
    # Each tag partner belongs to W-perp. So do the spare pairs.
    checks=[g for g,h in tags]
    for j,v in enumerate(raw):
        checks.append(v^spare[j][0]^reduce(xor,(spare[i][1] for i in range(j) if sp(raw[i],v)),0))
    assert len(checks)==375 and not any(sp(i,j) for i in checks for j in checks)
    return dict(n=n,m=11,rank=len(checks),seed=seed,tag_rows_per_block=52,
                encoding='little-endian bit positions, X then Z, integer as hex, 364 tags then 11 target rows LSB first',
                layout=layout,rows=[f'{g:0512x}' for g in checks])
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    obj=make(950101)
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,separators=(',',':'))+'\n',encoding='utf8')
    print(obj['rank'],[a['stop']-a['start'] for a in obj['layout']])
