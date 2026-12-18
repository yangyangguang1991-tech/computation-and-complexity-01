"""Compare two exact linear-complexity computations on memory-optimal words."""
from math import comb
import json
from memory_clocks import clock, minimum_memory


def binomial_shift(word,p):
    # Coefficients of W(1+X). Lucas's identity factors this into digit transforms.
    a = word.copy()
    size = len(a)
    stride = 1
    while stride < size:
        for base in range(0,size,p*stride):
            for offset in range(stride):
                indexes = [base+offset+j*stride for j in range(p)]
                old = [a[j] for j in indexes]
                for k,i in enumerate(indexes):
                    a[i] = sum(comb(j,k)*old[j] for j in range(k,p)) % p
        stride *= p
    return size-next((i for i,c in enumerate(a) if c),size)


def differences(word,p):
    current=word.copy()
    order=0
    while any(current):
        current=[(current[(i+1)%len(current)]-x)%p for i,x in enumerate(current)]
        order+=1
        assert order<=len(word)
    return order


def main():
    cases=[]
    for p,d in ((3,2),(3,3),(3,4),(3,5),(3,6),(5,2),(5,3),(5,4),(7,2),(7,3)):
        w=clock(p,d)
        m=p**(d-1)
        delta=[(w[(i+m)%len(w)]-x)%p for i,x in enumerate(w)]
        assert 0 not in delta
        lc=binomial_shift(w,p)
        assert lc==differences(w,p)
        dc=binomial_shift(delta,p)
        assert lc==m+dc
        cost=minimum_memory(p,d)
        if cost==d:
            assert dc>=3
        affine_columns=delta==delta[:m]*p
        if p==3 or d>=4:
            assert affine_columns and lc<=2*m
        cases.append({"p":p,"depth":d,"observed_memory":cost,"linear_complexity":lc,
                      "linear_complexity_of_stride_difference":dc,"affine_columns":affine_columns})
    print(json.dumps({"exact_feedback":cases},sort_keys=True,indent=2))


if __name__ == "__main__":
    main()
