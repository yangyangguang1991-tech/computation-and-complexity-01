"""Construct reproducible site rules from a finite simple graph and a proper coloring.

Usage: python site_design.py --layout site_graph_example.json [--dyadic]
An array 'colors' is optional. With no supplied coloring a deterministic greedy
coloring in vertex-index order is used. Default rules for two through six colors
use denominator 20; --dyadic uses the proved general construction.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path
import json

from verify_kernel_nonreversible import H, HT, HU, exact_range
from verify_site_chromatic import PALETTES

CENTRE=tuple(map(F,('.877535592342','-.216946557337','.166658867052')))
WIDTH=F(1,10**6)
POLYS=(H,HT,HU)


def check(ok,msg):
    if not ok: raise ValueError(msg)


def inverse(a):
    m=[list(row)+[F(i==j) for j in range(3)] for i,row in enumerate(a)]
    for j in range(3):
        pivot=next(i for i in range(j,3) if m[i][j]!=0)
        m[j],m[pivot]=m[pivot],m[j]
        v=m[j][j]
        m[j]=[x/v for x in m[j]]
        for i in range(3):
            if i!=j:
                factor=m[i][j]
                m[i]=[x-factor*y for x,y in zip(m[i],m[j])]
    return [row[3:] for row in m]


@lru_cache(None)
def contraction():
    jac=[[p.diff(j) for j in range(3)] for p in POLYS]
    a=inverse([[p.at(CENTRE) for p in row] for row in jac])
    c,t,u=CENTRE
    box=(t-WIDTH,t+WIDTH,u-WIDTH,u+WIDTH)
    # Evaluate only the distinct derivatives.
    memo={}
    def enclosure(poly):
        key=tuple(sorted(poly.items()))
        if key not in memo:
            memo[key]=exact_range(poly,c-WIDTH,c+WIDTH,box)
        return memo[key]
    jr=[[enclosure(p) for p in row] for row in jac]
    max_row=F(0)
    for i in range(3):
        row=F(0)
        for j in range(3):
            lo=hi=F(i==j)
            for k in range(3):
                v,w=[-a[i][k]*endpoint for endpoint in jr[k][j]]
                lo+=min(v,w); hi+=max(v,w)
            row+=max(abs(lo),abs(hi))
        max_row=max(max_row,row)
    check(max_row<F(1,4),'preconditioned derivative must be a contraction')
    src=Path(__file__).parent/'kernel_nonreversible_checks.json'
    prior=json.loads(src.read_text('utf8'))
    for i,key in enumerate(('c_interval','t_interval','u_interval')):
        l,h=map(F,prior[key])
        check(CENTRE[i]-WIDTH/4<l<=h<CENTRE[i]+WIDTH/4,'previous isolating interval')
    return a,max_row


@lru_cache(None)
def base_values(bits):
    a,q=contraction()
    scale=1<<(bits+12)
    z=CENTRE
    for step in range(bits+16):
        vals=[p.at(z) for p in POLYS]
        residual=[sum(v*w for v,w in zip(row,vals)) for row in a]
        if max(map(abs,residual))/(1-q) < F(1,1<<(bits+8)):
            break
        z=[F(((old-delta)*scale)//1,scale) for old,delta in zip(z,residual)]
        check(max(abs(x-y) for x,y in zip(z,CENTRE))<WIDTH,'refinement domain')
    else:
        raise ArithmeticError('fixed-point refinement did not finish')
    _,t,u=z
    scaled=u*scale**2/3
    shift=F(isqrt(scaled.numerator//scaled.denominator),scale)
    return (1+2*t)/3,(1-t)/3+shift,step


def graph_model(data):
    n=data['vertices']
    check(type(n) is int and n>0,'vertices must be a positive count')
    adj=[set() for _ in range(n)]
    for edge in data['edges']:
        check(isinstance(edge,list) and len(edge)==2,'expected two endpoints')
        i,j=edge
        check(type(i) is int and type(j) is int and 0<=i<n and 0<=j<n and i!=j,'invalid edge')
        adj[i].add(j); adj[j].add(i)
    if 'colors' in data:
        supplied=data['colors']
        check(isinstance(supplied,list) and len(supplied)==n and
              all(type(c) is int and c>=0 for c in supplied),'one nonnegative color per vertex')
        # Isolates can use any rule. They do not contribute to the edge palette.
        ids=sorted({supplied[i] for i in range(n) if adj[i]})
        remap={c:j for j,c in enumerate(ids)}
        colors=[remap[supplied[i]] if adj[i] else -1 for i in range(n)]
    else:
        colors=[-1]*n
        for i,neighbors in enumerate(adj):
            if neighbors:
                used={colors[j] for j in neighbors}
                colors[i]=next(c for c in range(len(used)+1) if c not in used)
    check(all(colors[i]!=colors[j] for i in range(n) for j in adj[i]),'supplied coloring is not proper')
    return colors


def design(data, force_dyadic=False):
    colors=graph_model(data)
    k=max(colors)+1
    out=dict(colors=colors,color_count=k,axis_order=['X','Y','Z'],
             weight_order=['hold','forward','backward'],isolated_color=-1,
             isolated_rule=[0,1,0])
    if not k:
        out.update(method='isolated',denominator=1,weights=[])
    elif k in PALETTES and not force_dyadic:
        out.update(method='rational_palette',denominator=20,weights=PALETTES[k])
    else:
        check(k>=2,'a graph with an edge needs two colors')
        bits=6*k+32
        denom=1<<bits
        base0,base1,_=base_values(bits)
        weights=[]
        for j in range(k):
            a=((base0+F(1,10000*8**j))*denom)//1
            b=(base1*denom)//1
            c=denom-a-b
            check(min(a,b,c)>0,'dyadic rule positivity')
            weights.append([hex(x) for x in (a,b,c)])
        out.update(method='dyadic_palette',denominator_power_of_two=bits,
                   numerator_encoding='hexadecimal',weights=weights)
    return out


def selfcheck():
    example=json.loads((Path(__file__).parent/'site_graph_example.json').read_text('utf8'))
    check(design(example)['color_count']==3,'example color count')
    check(design({'vertices':3,'edges':[]})['method']=='isolated','empty graph')
    check(design({'vertices':4,'edges':[[0,1],[1,2],[2,0]]})['colors']==[0,1,2,-1],'greedy and isolate')
    try:
        design({'vertices':2,'edges':[[0,1]],'colors':[4,4]})
    except ValueError:
        pass
    else:
        raise ArithmeticError('improper coloring accepted')
    rows={}
    for k in [2,7,15]:
        data={'vertices':k,'edges':[[i,j] for i in range(k) for j in range(i)]}
        plan=design(data,True)
        bits=plan['denominator_power_of_two']
        weights=[[int(x,16) for x in row] for row in plan['weights']]
        require_gap=F(1,10**10*64**(k-2))
        check(52*F(1,1<<bits)<require_gap/2,'rounding budget')
        check(len({tuple(x) for x in weights})==k and all(sum(w)==1<<bits and min(w)>0 for w in weights),'dyadic reconstruction')
        rows[str(k)]=dict(bits=bits,iterations=base_values(bits)[2],different_rules=len(weights))
    return dict(sample=design(example),dyadic=rows,contraction_below='1/4')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--layout',type=Path,help='input graph and optional vertex colors in JSON')
    parser.add_argument('--dyadic',action='store_true',help='use the general binary construction for every nonempty graph')
    args=parser.parse_args()
    obj=design(json.loads(args.layout.read_text('utf-8-sig')),args.dyadic) if args.layout else selfcheck()
    print(json.dumps(obj,sort_keys=True,indent=2))
