"""Finite checks for the five-center and half-overlap arguments. Requires NumPy."""
from collections import Counter
from itertools import combinations, permutations, product
from math import prod
import numpy as np

def field_check():
    # Use two bit planes for a word in GF(4)^17. The generator is the elliptic quadric.
    times = np.array([[0]*4,[0,1,2,3],[0,2,3,1],[0,3,1,2]], dtype=np.uint8)
    def basis(A):
        pivots=[]
        A=A.copy()
        for c in range(A.shape[1]):
            k=len(pivots)
            choices=np.flatnonzero(A[k:,c])
            if choices.size==0:
                continue
            t=k+choices[0]
            A[[t,k]]=A[[k,t]]
            v=A[k,c]
            A[k]=times[times[v,v],A[k]]
            coeff=A[:,c].copy()
            coeff[k]=0
            A ^= times[coeff[:,None],A[k]]
            pivots.append(c)
        return A[:len(pivots)],pivots
    G=np.zeros((4,17),np.uint8)
    G[3,16]=1
    for j in range(16):
        u,v=divmod(j,4)
        G[:,j]=1,u,v,times[u,u]^times[u,v]^times[2,times[v,v]]
    G,first=basis(G)
    H=times[G,G]
    assert np.all(np.bitwise_xor.reduce(times[G[:,None,:],H[None,:,:]],axis=2)==0)
    # Choose representatives zero on the information set. Solve the remaining checks.
    cols=sorted(set(range(17))-set(first))
    reduced,dep=basis(H[:,cols])
    free=sorted(set(range(len(cols)))-set(dep))
    assert len(free)==9
    reps=np.zeros((9,17),np.uint8)
    for i,c in enumerate(free):
        reps[i,cols[c]]=1
        reps[i,[cols[j] for j in dep]]=reduced[:,c]
    assert len(basis(np.vstack((reps,G)))[1])==13
    def words(rows):
        out=[0]
        for row in rows:
            offsets=[sum((int(x)&1)<<i | (int(x)>>1)<<(17+i)
                         for i,x in enumerate(times[a,row])) for a in range(4)]
            out=[x^y for y in offsets for x in out]
        return out
    A=words(G)
    def wt(x):return ((x | x>>17)&131071).bit_count()
    assert set(map(wt,A))=={0,12,16}
    # Translation of the zero set by a codeword is an XOR permutation of its mask.
    masks=[((1<<256)-1)//(1+(1<<s)) for s in (1,2,4,8,16,32,64,128)]
    dist=Counter()
    groups=Counter()
    for y in words(reps)[1:]:
        zero=[i for i,a in enumerate(A) if wt(y^a)%4==0]
        if len(zero)<=128:continue
        dist[len(zero)]+=1
        origin=sum(1<<i for i in zero)
        orbit=[origin]
        for j,mask in enumerate(masks):
            h=1<<j
            orbit.extend([((v&mask)<<h)|((v>>h)&mask) for v in orbit])
        groups.update(orbit[i] for i in zero)
    assert dist=={136:24480,160:1020}
    assert Counter(groups.values())=={32:104040,64:2550}
    print("External cosets and multiplicities",dict(dist),dict(Counter(groups.values())),flush=True)

indices=range(5)
def pairing_check():
    # Color the ten edges by their missing point, requiring a matching in every color.
    edges=list(combinations(indices,2))
    systems=[]
    def search(labels,used):
        if len(labels)==10:
            systems.append(dict(zip(edges,labels)))
            return
        x,y=edges[len(labels)]
        for z in set(indices)-{x,y}-used[x]-used[y]:
            nxt=used.copy()
            nxt[x]=used[x]|{z}
            nxt[y]=used[y]|{z}
            search(labels+[z],nxt)
    search([],[set() for _ in indices])
    assert len(systems)==6
    def test(U,V,i,j):
        p=U[min(i,j),max(i,j)]
        return j==V[min(i,p),max(i,p)]
    pairs=[(U,V) for U,V in product(systems,repeat=2) if all(
        test(U,V,i,j)==test(V,U,j,i) for i,j in permutations(indices,2))]
    assert len(pairs)==6 and all(U==V for U,V in pairs)

def matrix_list():
    eye=np.eye(4,dtype=int)
    H=np.array([[-1,-1,-1,-1],[1,-1,-1,1],[1,1,-1,-1],[1,-1,1,-1]])
    def sign(i,j):return 1 if (j-i)%5 in (1,4) else -1
    def valid(x,i,j):
        return (np.array_equal(x@x.T,4*eye) and
                np.all(x.prod(axis=1)==sign(i,j)) and np.all(x.prod(axis=0)==-sign(i,j)))
    rot=[]
    for v in product((1,-1),repeat=6):
        z=-eye.copy()
        for (a,b),s in zip(combinations(range(4),2),v):
            z[a,b]=s
            z[b,a]=-s
        if np.array_equal(z@z.T,4*eye):rot.append(z)
    assert len(rot)==16
    top={j:H if sign(0,j)>0 else H.T for j in range(1,5)}
    def candidates(i):
        middle=3*i%5
        for z in rot:
            row=[]
            for j in range(1,5):
                if j==i:block=0*eye
                elif j==middle:block=top[j]
                else:
                    twice=(z if sign(i,j)>0 else z.T)@top[j]
                    assert not (twice%2).any()
                    block=twice//2
                    if not valid(block,i,j):break
                row.append(block)
            if len(row)==4:yield np.hstack(row)
    choices=[list(candidates(i)) for i in range(1,5)]
    assert list(map(len,choices))==[8]*4
    for rest in product(*choices):
        cols=[0*eye,H]
        for i in (2,3,4):
            val=-rest[i-1]@rest[0].T@H
            if (val%4).any() or not valid(val//4,i,0):break
            cols.append(val//4)
        if len(cols)!=5:continue
        block=np.hstack([np.vstack(cols),np.vstack([np.hstack(list(top.values())),*rest])])
        if np.array_equal(block@block.T,16*np.eye(20,dtype=int)):yield block

def matches(M):
    perms=list(permutations(range(4)))
    forbidden={}
    for a,b,c in combinations(indices,3):
        bad=np.zeros((24,24,24),bool)
        for u,v,w in product(range(4),repeat=3):
            for s,t in product((1,-1),repeat=2):
                X,Y,Z=M[4*a+u],s*M[4*b+v],t*M[4*c+w]
                if np.count_nonzero((X==Y)&(X==Z))<3:continue
                active=[]
                for group,site,diff in [(a,u,Y-Z),(b,v,Z-X),(c,w,X-Y)]:
                    active.append([k for k,perm in enumerate(perms) if not diff[group*4+perm[site]]])
                bad[np.ix_(*active)]=True
        forbidden[a,b,c]=bad
    def extend(seq):
        j=len(seq)
        if j==5:
            yield [4*i+x for i,p in enumerate(seq) for x in perms[p]]
            return
        ok=np.ones(24,bool)
        for a,b in combinations(range(j),2):
            ok &= ~forbidden[a,b,j][seq[a],seq[b]]
        for k in np.flatnonzero(ok):yield from extend(seq+[k])
    yield from extend([])

def forbidden_configuration(M,matching):
    # Each opposite pair has two lifts. Precompute the two neighborhood masks.
    left=[0]*40
    right=[0]*40
    for i in range(20):
        for j in range(20):
            if M[i,j]:
                for bit in (0,1):
                    u=2*i+bit
                    v=2*j+(bit^int(M[i,j]<0))
                    left[u]|=1<<v
                    right[v]|=1<<u
        for bit in (0,1):
            left[2*i+bit]|=3<<(2*matching[i])
            right[2*matching[i]+bit]|=3<<(2*i)
    assert all(x.bit_count()==18 for x in left+right)
    def neighbors(bits):
        while bits:
            one=bits & -bits
            yield one.bit_length()-1
            bits^=one
    for x in range(0,34,2):
        for y in range(x+2,36):
            pair=left[x]&left[y]
            if pair.bit_count()<4:continue
            for z in range((y|1)+1,38):
                trio=pair&left[z]
                if trio.bit_count()<4:continue
                for w in range((z|1)+1,40):
                    common=trio&left[w]
                    if common.bit_count()<4:continue
                    if common.bit_count()>4:return True
                    also=(1<<40)-1
                    hits=used=0
                    for v in neighbors(common):
                        also &= right[v]
                        hits |= right[v]
                        used |= 3<<(v&~1)
                    if also.bit_count()>4:return True
                    for u in (x,y,z,w):
                        hits |= 3<<(u&~1)
                        used |= left[u]
                    if hits.bit_count()+used.bit_count()<=78:return True
    return False

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    field_check()
    pairing_check()
    cases=list(matrix_list())
    assert len(cases)==8
    for i,M in enumerate(cases,1):
        total=0
        for matching in matches(M):
            assert forbidden_configuration(M,matching)
            total+=1
        assert total==6128
        print("Block",i,"matches",total,"survivors",0,flush=True)
