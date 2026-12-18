"""Independent finite checks using strings of local Pauli labels and direct projections."""
from pathlib import Path
from itertools import combinations
from collections import defaultdict
import json
def rank(A):
    B=list(A)
    n=0
    while B:
        i=max(B)
        if i==0:break
        B=[r if r.bit_length()!=i.bit_length() else r^i for r in B]
        n+=1
    return n
def verify(rec):
    C=rec['columns'];p=rec['n'];r=rec['r'];full=rec['model']=='P'
    assert len(C)==p and (0<rec['D']<4**p)
    cols=[(x,z,x^z) if full else (x,) for x,z in C]
    def letters(v):return [((v>>i)&1)+2*((v>>(p+i))&1) for i in range(p)]
    def label(i,j):return (C[i][0]>>j&1)*2+(C[i][1]>>j&1)
    R=[[label(i,j) for i in range(p)] for j in range(r)]
    L=letters(rec['D'])
    assert full or not any(x&1 for x in L)
    def anti(a,b):return int(a!=0 and b!=0 and a!=b)
    assert not any(sum(anti(i,j) for i,j in zip(a,b))%2 for a,b in combinations(R+[L],2))
    assert rank([sum(x<<(2*i) for i,x in enumerate(Ri)) for Ri in R+[L]])==r+1
    points={}
    for i,values in enumerate(cols):
        for j,x in enumerate(values,1):
            assert x not in points and 0<x<(1<<r)
            assert x==sum(anti(j,h[i])<<b for b,h in enumerate(R))
            points[x]=(i,j)
    H=set(range(1,1<<r))-points.keys()
    spectra=defaultdict(list)
    for a,pair in points.items():spectra[a].append([pair])
    for a,b in combinations(points,2):
        if points[a][0]==points[b][0]:continue
        H.discard(a^b)
        spectra[a^b].append([points[a],points[b]])
    assert H==set(rec['holes'])
    edges={a^b for a,b in combinations(H,2)}
    assert len(edges)==len(H)*(len(H)-1)//2 and not H&edges
    T=[]
    for a,b,c in combinations(sorted(H),3):
        for u in points:
            if u^a^b in points and u^a^c in points:
                terms=[points[x^a^u] for x in (a,b,c)]
                assert len({i for i,k in terms})==3
                T.append([u^a,[a,b,c],terms])
    assert len(T)==len(rec['triangles'])<=1
    if T:
        t=rec['triangles'][0]
        assert rec['deleted'] in T[0][1] and T[0][0]==t[0]
        assert [z[0] for z in t[1]]==T[0][1]
        for (x,v),term in zip(t[1],T[0][2]):
            assert [(i,a) for i,a in enumerate(letters(v)) if a]==[term]
    retained=H-{rec['deleted']}
    assert retained==set(rec['retained'])
    sizes=[]
    for a,b in combinations(sorted(retained),2):
        words=spectra[a^b]
        assert words
        for word in words:assert sum(anti(v,L[j]) for j,v in word)%2==1
        sizes.append(len(words))
    assert sum(sizes)==rec['crossing_errors']
    # Pair or triangle projection bounds, attained by keeping one half in each remaining sector.
    assert len(H)-3*len(T)>=2
    twice_upper=2+2*len(T)+(len(H)-3*len(T))
    assert twice_upper==2+len(retained)==rec['twice_ratio']
    return dict(model=rec['model'],n=p,r=r,K_power=p-r,holes=sorted(H),triangles=T,cross_multiplicities=sizes,
                twice_linear=4,twice_unrestricted=twice_upper,checked_error_labels=sum(map(len,spectra.values())))
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    source=Path(__file__).with_name('witness_systematic.json')
    data=json.loads(source.read_text(encoding='utf8'))
    A=[verify(t) for t in data['examples']]
    assert len(A)==4 and {(t['model'],len(t['holes']),len(t['triangles'])) for t in A}=={(x,h,b) for x in 'XP' for h,b in [(3,0),(5,1)]}
    print(A)
    Path(__file__).with_suffix('.json').write_text(json.dumps(dict(passed=True,examples=A),indent=1)+'\n',encoding='utf8')
