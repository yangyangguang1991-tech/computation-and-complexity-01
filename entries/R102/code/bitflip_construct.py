"""Construct maximal bit-flip codes. Use 'python -I bitflip_construct.py p K [index]'.
Coordinates are numbered from the least significant bit. Every active logical
state is tensored with plus states on the high-order inactive qubits.
The optional logical index is zero based. No exponential list is materialized.
"""
from pathlib import Path
import sys,json
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).resolve().parent))
from bitflip_seeds import data,columns,templates,bits,span,slot_counts,evalrow

def recipe(p,K):
    if p<10 or K<1 or (K-1).bit_length()>p-p.bit_length():
        raise ValueError('need p>=10 and 1<=K<=2^(p-ceil(log2(p+1)))')
    r=dict(physical=p,dimension=K)
    if K==1:
        r.update(active=0,mode='eigenline')
    elif K<32:
        if str(K) in data['arrays']:
            r.update(active=5 if K==3 else 6,mode='arrays')
        else:r.update(active=data['classical'][str(K)][0],mode='classical')
    else:
        h=max(6,(K-1).bit_length())
        k=4
        while (1<<k)-k-1<h:k+=1
        q=h+k
        B=1<<k
        M=1<<(h-3)
        loss=8*M-K
        counts=slot_counts(M,loss)
        assert sum(x*y for x,y in counts.items())==K and sum(counts.values())==M
        assert min(counts.values())>=0 and q<=p
        r.update(active=q,mode='top' if loss==1 else 'menu',scale=k,cosets=M,
                 coset_runs=[[c,a] for c,a in sorted(counts.items()) if a])
    r['frozen_plus']=p-r['active']
    return r

@lru_cache(None)
def geometry(k,d,kind):
    coeff=columns(k,d,kind)
    def mask(v):
        a=evalrow(coeff,v)
        assert a%2==0
        return a//2
    pivots={}
    for i in bits(k+3):
        v=mask(i)
        while v:
            j=v.bit_length()-1
            if j not in pivots:
                pivots[j]=v
                break
            v^=pivots[j]
        assert v
    # Unused pivot positions span a direct complement to the image.
    free=[x for i,x in enumerate(bits(d-1)) if i not in pivots]
    assert len(free)==d-k-4
    base=min(k,5)
    parts={}
    for family in templates(base,kind):
        pieces=[]
        for b,D in family:
            generators=D+bits(k+3)[base+3:]
            pieces.append([mask(b^v) for v in span(generators)])
        parts[len(family)]=pieces
    return free,parts

def column(r,index):
    if not 0<=index<r['dimension']:raise ValueError('index out of range')
    mode=r['mode']
    key=str(r['dimension'])
    if mode=='eigenline':return ('X',[0])
    if mode=='classical':return ('Z',[data['classical'][key][1][index]])
    if mode=='arrays':return ('X',data['arrays'][key][index])
    free,parts=geometry(r['scale'],r['active']+1,mode)
    pos=0
    for count,total in r['coset_runs']:
        if index<count*total:
            j,b=divmod(index,count)
            rep=sum(a for i,a in enumerate(free) if ((pos+j)>>i)&1)
            return ('X',[rep^x for x in parts[count][b]])
        index-=count*total
        pos+=total
    raise RuntimeError('bad coset index')

def check():
    # Test every rank on 15 qubits via exact masks of the translated partitions.
    cache={}
    def check_local(k,q,kind):
        free,parts=geometry(k,q+1,kind)
        whole=span(free)
        masks=[]
        for b in whole:
            opts={}
            for count,B in parts.items():
                items=[x^b for L in B for x in L]
                assert len(B)==count and len(set(items))==len(items)==8<<k
                assert max(items)<1<<q
                opts[count]=sum(1<<x for x in items)
            assert len(set(opts.values()))==1
            masks.append(opts)
        return masks
    for K in range(1,2049):
        r=recipe(15,K)
        if K>=32:
            key=(r['scale'],r['active'],r['mode'])
            if key not in cache:cache[key]=check_local(*key)
            masks=cache[key]
            used=0
            idx=0
            for n,t in r['coset_runs']:
                for j in range(t):
                    bits_here=masks[idx][n]
                    assert not used&bits_here
                    used|=bits_here
                    idx+=1
            assert used==(1<<(1<<r['active']))-1 and idx==len(masks)
        for i in sorted({0,K//2,K-1}):
            _,L=column(r,i)
            assert min(L)>=0 and max(L)<1<<r['active']
    big=[]
    for p in [10,11,15,16,17,24,31,32,63,127,255,511]:
        A=1<<(p-p.bit_length())
        for K in [1,3,31,32,33,A//2,A-1,A]:
            r=recipe(p,K)
            for index in {0,K//2,K-1}:
                _,L=column(r,index)
                assert max(L)<1<<r['active'] and len(L)==len(set(L))
        big.append(dict(p=p,largest=A))
    return dict(passed=True,all_dimensions_on_15=2048,geometries=len(cache),
        tests=big,examples=[recipe(15,x) for x in [3,31,32,33,63,511,1023,2047,2048]])

if __name__=='__main__':
    if not __debug__:raise SystemExit('keep assertions enabled')
    if len(sys.argv)==1:
        obj=check()
        Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
        print(obj['all_dimensions_on_15'],obj['geometries'])
    else:
        if len(sys.argv) not in [3,4]:raise SystemExit('usage: bitflip_construct.py p K [index]')
        r=recipe(int(sys.argv[1]),int(sys.argv[2]))
        if len(sys.argv)==4:
            i=int(sys.argv[3])
            basis,labels=column(r,i)
            r.update(logical_index=i,active_basis=basis,active_labels=labels,
                normalization='uniform positive amplitudes 1/sqrt(number of labels)')
        print(json.dumps(r,indent=2))
