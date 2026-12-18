from itertools import permutations,combinations
def simplex():
    return tuple(sorted(sum(((i&j).bit_count()%2)<<(i-1) for i in range(1,8)) for j in range(8)))
def frames():
    root=set()
    for p in permutations(range(1,8)):
        a=tuple(sorted(sum(((p[i]&j).bit_count()%2)<<i for i in range(7))for j in range(8)))
        root.add(a)
    return sorted({tuple(sorted(s^d for s in C))for C in root for d in range(128) if d.bit_count()%2==0})
def odd(T):
    col={}
    for u in sorted(T):
        if u in col:continue
        col[u]=1
        q=[u]
        for v in q:
            for w in T:
                if w==v or (w^v).bit_count()==4:continue
                if w in col:
                    if col[w]==col[v]:return True
                else:
                    col[w]=-col[v]
                    q.append(w)
    return False
C=frames()
print(len(C),simplex())
V=set(x for x in range(128)if x.bit_count()%2==0)
D=[set(t) for t in C]
compat=[set(i for i,v in enumerate(D) if i>j and v.isdisjoint(u))for j,u in enumerate(D)]
count=0
def test(L,S,U):
    global count
    if len(L)==6:
        count+=1
        if odd(U):print('found',L,[C[i] for i in L],sorted(U));return True
        return False
    for i in sorted(S):
        Z=S&compat[i]
        if len(Z)+len(L)+1>=6 and test(L+[i],Z,U-D[i]):return True
    return False
i=C.index(simplex())
print('id',i)
test([i],{j for j in range(len(C)) if D[i].isdisjoint(D[j])},V-D[i])
print('tested',count)
