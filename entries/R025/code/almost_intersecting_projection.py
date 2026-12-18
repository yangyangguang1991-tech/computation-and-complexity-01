"""Concentrate disjoint pairs of a uniform family on 2d+1 elements over GF(2).

Input JSON is {"width": 7, "family": [integer subset masks, ...]}.
Bit 0 denotes the first element. The common omitted element is the last one.
"""
from itertools import combinations
import json
from math import comb
from pathlib import Path
import sys
from pauli_hardware_capacity import capacity as two_axis_capacity


def disjoint_pairs(family):
    pairs, used = [],set()
    for a,b in combinations(family,2):
        if not a & b:
            if a in used or b in used:
                raise ValueError('A member has more than one disjoint partner')
            pairs.append((a,b))
            used.update((a,b))
    return pairs


def maximum_family_size(ground, uniformity, budget):
    """Every member has at most one disjoint partner; at most budget pairs in total."""
    d=uniformity
    if ground<0 or d<1 or budget<0:
        raise ValueError('Expected positive uniformity and nonnegative size and budget')
    if ground<d:
        return 0
    if d==1:
        return min(ground,1+int(budget>0))
    if ground<2*d:
        return comb(ground,d)
    if ground==2*d:
        half=comb(ground,d)//2
        return half+min(budget,half)
    if ground==2*d+1:
        return two_axis_capacity(2*d,budget)
    if d==2:
        return max(ground - 1,3+min(budget,3))
    return comb(ground - 1,d-1)


def project(width, family):
    d=width//2
    if width!=2*d+1 or d<1:
        raise ValueError('The ground set must have size 2d+1 with d positive')
    family=sorted(family)
    if len(set(family))!=len(family) or any(a<0 or a>=1<<width or a.bit_count()!=d for a in family):
        raise ValueError('Expected distinct d-subsets of the indicated ground set')
    original=disjoint_pairs(family)
    last=1<<(width-1)
    image_basis,kernel_basis={},{}
    for a in family:
        if a&last:
            face=a^last
            leftover={face}
            image={face|(1<<i) for i in range(width-1) if not face&(1<<i)}
        else:
            image,leftover={a},set()
        while image:
            pivot=max(image)
            if pivot not in image_basis:
                image_basis[pivot]=(image,leftover)
                break
            other,remainder=image_basis[pivot]
            image^=other
            leftover^=remainder
        if not image:
            while leftover:
                pivot=max(leftover)
                if pivot not in kernel_basis:
                    kernel_basis[pivot]=leftover
                    break
                leftover^=kernel_basis[pivot]
            assert leftover
    assert all(a&b for a in image_basis for b in kernel_basis)
    output=sorted([*image_basis,*(last|b for b in kernel_basis)])
    pairs=disjoint_pairs(output)
    assert len(output)==len(family) and len(pairs)<=len(original)
    assert all(a|b==last-1 for a,b in pairs)
    return output,{'members':len(output),'originalPairs':len(original),'alignedPairs':len(pairs),
                   'imageDimension':len(image_basis),'kernelDimension':len(kernel_basis)}


if __name__=='__main__':
    data=json.loads(Path(sys.argv[1]).read_text(encoding='utf-8'))
    result,audit=project(data['width'],data['family'])
    print(json.dumps({'width':data['width'],'family':result,'audit':audit},indent=2))
