"""Exact two-level tree reductions for the BKMN bounded-round decision proof.

Python 3.10+ standard library only. Run with --write for an adjacent JSON file.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
import json
import sys


def require(condition):
    if not condition:
        raise ArithmeticError("exact reduction check failed")


def add_rows(rows):
    return tuple(sum(row) for row in zip(*rows))


def mix(rows, weights):
    return tuple(sum(weights[j]*rows[j][i] for j in weights)
                 for i in range(len(rows[0])))


def reduce_cone(columns):
    """Represent sum(columns) by a nonnegative combination of at most d.

    Reduce the matrix once. Then pivot the coefficient dictionary whenever
    eliminating one generator would make another coefficient negative.
    """
    n = len(columns)
    d = len(columns[0])
    matrix = [list(map(F, row)) for row in zip(*columns)]
    base = []
    for j in range(n):
        i = len(base)
        k = next((k for k in range(i,d) if matrix[k][j]), None)
        if k is None:
            continue
        matrix[k],matrix[i] = matrix[i],matrix[k]
        pivot = matrix[i][j]
        matrix[i] = [x/pivot for x in matrix[i]]
        for k in range(d):
            if k == i or not matrix[k][j]:
                continue
            pivot = matrix[k][j]
            matrix[k] = [a-pivot*b for a,b in zip(matrix[k],matrix[i])]
        base.append(j)
        if len(base) == d:
            break
    expressions = {j:[matrix[i][j] for i in range(len(base))]
                   for j in range(n) if j not in base}
    w = [F(1)]*n
    while expressions:
        j,v = expressions.popitem()
        if not any(v):
            w[j] = F(0)
            continue
        step,drop = min((w[base[i]]/x,i) for i,x in enumerate(v) if x>0)
        w[j] += step
        for i,k in enumerate(base):
            w[k] -= step*v[i]
        require(w[base[drop]] == 0)
        base[drop] = j
        for k,u in expressions.items():
            a = u[drop]/v[drop]
            x = [r-a*s for r,s in zip(u,v)]
            x[drop] = a
            expressions[k] = x
    result = {j:t for j,t in enumerate(w) if t}
    require(len(result)<=d and min(result.values())>0)
    require(mix(columns,result)==add_rows(columns))
    return result


def experiment(seed,symmetric):
    rng = Random(seed)
    sides = range(2)
    xy = list(product(sides,repeat=2))
    events = list(product(sides,repeat=4))
    branch = 36
    J = range(branch)
    mass = sum(range(1,branch+1))
    def perm():
        return rng.sample(range(1,branch+1),branch)
    def coin():
        d = rng.randint(1,7)
        return d,8-d
    def table():
        if symmetric:
            x,y=coin()
            return [x,0,0,y]
        points=[0]+sorted(rng.sample(range(1,8),3))+[8]
        return [b-a for a,b in zip(points,points[1:])]
    ideal = {key:table() for key in xy}
    first = [perm() for _ in sides]
    second = [[perm() for _ in sides] for _ in J]
    # Simulator rows indexed by (party,local input,own ideal output).
    simkeys = list(product(sides,repeat=3))
    sims = {}
    for key in simkeys:
        row=perm()
        for h in J:
            for j,x in enumerate(perm()):
                sims[h,j,key]=row[h]*x,coin()
    def raw(h,j):
        A,B=[coin() for _ in sides],[coin() for _ in sides]
        real,qa,qb=[],[],[]
        for x,y,i,l in events:
            real.append(first[x][h]*second[h][y][j]*A[x][i]*B[y][l])
            def sim(index,z):
                w,r=sims[h,j,index]
                return w*r[z]
            f = ideal[x,y]
            qa.append(sum(f[2*u+l]*sim((0,x,u),i) for u in sides))
            qb.append(sum(f[2*i+v]*sim((1,y,v),l) for v in sides))
        masses=[sims[h,j,key][0] for key in simkeys]
        return masses,real,qa,qb
    leaves = {(h,j):raw(h,j) for h,j in product(J,repeat=2)}
    def stats(h,j):
        masses,real,qa,qb=leaves[h,j]
        output=[v for e,v in zip(events,real) if not symmetric or e[2]==e[3]]
        diff=[sum(abs(u-v) for u,v in zip(real[k:k+4],q[k:k+4]))
              for q in (qa,qb) for k in range(0,16,4)]
        return masses+output+diff
    D=26 if symmetric else 34
    roots = [[first[x][h] for x in sides]+list(add_rows([stats(h,j) for j in J])) for h in J]
    require(len(roots[0])==D)
    chosen = reduce_cone(roots)
    rows = {}
    scales = {}
    for h,r in chosen.items():
        cols = [[second[h][y][j] for y in sides]+stats(h,j) for j in J]
        rows[h]=reduce_cone(cols)
        for j,s in rows[h].items():
            scales[h,j]=r*s
    require(all(sum(first[x][h]*r for h,r in chosen.items())==mass for x in sides))
    for h,row in rows.items():
        require(all(sum(second[h][y][j]*s for j,s in row.items())==mass for y in sides))
    # Independently re-evaluate the scaled leaf laws, including off-diagonal
    # outcomes omitted from the compressed statistic for symmetric targets.
    def evaluate(scales):
        sums=[[F(0)]*16 for _ in range(3)]
        simsums=[F(0)]*8
        error=[F(0)]*8
        for key,s in scales.items():
            ms,*laws=leaves[key]
            for i,x in enumerate(ms):
                simsums[i]+=s*x
            for row,law in zip(sums,laws):
                for i,x in enumerate(law):
                    row[i]+=s*x
            for k,q in enumerate(laws[1:]):
                for i,(u,v) in enumerate(zip(laws[0],q)):
                    error[4*k+i//4]+=abs(s*u-s*v)
        require(simsums==[mass**2]*8)
        normal=mass**2*64
        for row in sums:
            require(all(sum(row[k:k+4])==normal for k in range(0,16,4)))
        correct=[]
        for k,key in enumerate(xy):
            correct.append(sum(abs(u-v*mass**2*8) for u,v in
                               zip(sums[0][4*k:4*k+4],ideal[key])))
        return [F(x,2*normal) for x in correct+error],sums[0]
    original,old_out=evaluate(dict.fromkeys(leaves,F(1)))
    final,new_out=evaluate(scales)
    require(original==final)
    require(all(u==v for e,u,v in zip(events,old_out,new_out)
                if not symmetric or e[2]==e[3]))
    return dict(seed=seed,symmetric=symmetric,bound=D,
                first_branch_count=len(chosen),
                second_branch_counts=sorted(set(map(len,rows.values()))),
                leaves_before=len(leaves),leaves_after=len(scales),
                tv_per_input_before_and_after=list(map(str,final)),
                off_diagonal_changed=(old_out!=new_out),
                max_scale_denominator_bits=max(t.denominator.bit_length()
                                               for t in scales.values()))


if __name__=='__main__':
    data=dict(passed=True,arithmetic="exact integer and rational",
              note="Two private-coin message trees. Finite examples only.",
              tv_order="uncorrupted, Alice, Bob, each in input order 00,01,10,11",
              results=[experiment(7101,False),experiment(7102,True)])
    text=json.dumps(data,indent=2,sort_keys=True)
    if "--write" in sys.argv:
        Path(__file__).with_suffix(".json").write_text(text+"\n",encoding="utf-8")
    print(text)
