from e27_57screen import *
def extra(lev):
    rows=[]
    for j in J:
        pair=A^j
        es=[e for e in E if e&j==e]
        fs=[f for f in E if f&pair and f&j]
        ws=sum(W(e,f)for e in es for f in fs)
        st=sum(W(e,pair)for e in es)
        sf=sum(W(e,f|pair)for e in es for f in es)
        rows.append(2*st+3*ws-2*sf)
    return rows
def test(h,alpha,lev=1):
    groups=poly(h,alpha);X=CB(h)
    cases={tuple(map(int,x.split()[:6]))for x in open('work/e27_57bad'+str(h)+'a'+str(alpha)+'.txt')}
    bad=[]
    ex=np.array(extra(lev));assert np.min(ex@X)>=0
    for bits,goals in groups.items():
        t=[(p,v)for p,v in goals if p in cases]
        if not t:continue
        run=lpr(np.vstack([cond(bits),ex]),X)
        for p,v in t:
            val,lp,rows=run(v)
            if val>1e-6:bad.append((p,val))
    print(h,len(cases),len(bad),bad[:20],flush=True)
if __name__=='__main__':
    for h in (2,3,4,5):test(h,2 if h==2 else 6)
