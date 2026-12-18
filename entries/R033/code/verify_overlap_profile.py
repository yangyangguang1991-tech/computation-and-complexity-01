"""Exact checks for the overlap random-measurement coverage theorem. Python 3.9+."""
from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, log, log1p
import argparse
import heapq
import json


def parts(total, cells):
    if cells == 1:
        yield (total,)
    else:
        for head in range(total + 1):
            for tail in parts(total - head, cells - 1):
                yield (head,) + tail


def projection(counts, roles):
    result = [0] * (1 << len(roles))
    for pattern, multiplicity in enumerate(counts):
        key = sum(((pattern >> role) & 1) << j for j, role in enumerate(roles))
        result[key] += multiplicity
    return tuple(result)


def type_probability(counts, p):
    r = len(counts).bit_length() - 1
    n = sum(counts)
    ones = sum(bin(k).count('1') * c for k, c in enumerate(counts))
    factor = factorial(n)
    for count in counts:
        factor //= factorial(count)
    return factor * p ** ones * (1 - p) ** (r * n - ones)


def packing_simplex(rows, limits, varcount):
    # Bland's rule. Each row is x_basic = limit - sum(coeff * x_nonbasic).
    rows = [{j: F(1) for j in row} for row in rows]
    limits = list(limits)
    original_limits = limits[:]
    original_rows = [tuple(row) for row in rows]
    basic = [varcount + i for i in range(len(rows))]
    gains = {j: F(1) for j in range(varcount)}
    objective = F(0)

    def subtract(lhs, scale, rhs):
        for col, val in rhs.items():
            coef = lhs.get(col, 0) - scale * val
            if coef:
                lhs[col] = coef
            elif col in lhs:
                del lhs[col]

    while any(v > 0 for v in gains.values()):
        enter = min(j for j, v in gains.items() if v > 0)
        candidates = [(limits[i] / row[enter], basic[i], i) for i, row in enumerate(rows)
                      if row.get(enter, 0) > 0]
        _, leave, i = min(candidates)
        pivot = rows[i].pop(enter)
        newrow = {j: val / pivot for j, val in rows[i].items()}
        newrow[leave] = 1 / pivot
        limit = limits[i] / pivot
        for k, row in enumerate(rows):
            if k != i and enter in row:
                scale = row.pop(enter)
                limits[k] -= scale * limit
                subtract(row, scale, newrow)
        improve = gains.pop(enter)
        objective += improve * limit
        subtract(gains, improve, newrow)
        rows[i], limits[i], basic[i] = newrow, limit, enter
    primal = {j: limits[i] for i, j in enumerate(basic) if j < varcount}
    dual = [-gains.get(varcount + i, F(0)) for i in range(len(rows))]
    assert all(x >= 0 for x in list(primal.values()) + dual)
    dual_columns = [F(0)] * varcount
    for row, rhs, y in zip(original_rows, original_limits, dual):
        assert sum(primal.get(j, F(0)) for j in row) <= rhs
        for j in row:
            dual_columns[j] += y
    assert min(dual_columns) >= 1
    assert sum(primal.values()) == sum(y*b for y, b in zip(dual, original_limits)) == objective
    return objective


def projection_lp(edges, n, p):
    r = len(edges[0])
    types = [a+(0,) for a in parts(n, (1 << r)-1)]
    rows = defaultdict(list)
    limits = {}
    faces = [roles for k in range(1, r+1) for roles in combinations(range(r), k)]
    for i, e in enumerate(edges):
        for j, t in enumerate(types):
            for roles in faces:
                face = projection(t, roles)
                key = roles, tuple(e[k] for k in roles), face
                rows[key].append(i * len(types) + j)
                if key not in limits:
                    limits[key] = type_probability(face, p)
    return packing_simplex(rows.values(), [limits[k] for k in rows], len(edges)*len(types))


def graph_flow(edges, n, p):
    # One integer unit is denominator(p)^(-2n). Reverse arcs hold residual flow.
    denom, numer = p.denominator, p.numerator
    scale = denom ** (2 * n)
    ids = {}
    graph = []

    def node(key):
        if key not in ids:
            ids[key] = len(graph)
            graph.append([])
        return ids[key]

    def arc(a, b, capacity):
        graph[a].append([b, len(graph[b]), capacity])
        graph[b].append([a, len(graph[a])-1, 0])

    source, sink = node('source'), node('sink')
    for side in (0, 1):
        for v in {e[side] for e in edges}:
            for i in range(n+1):
                k = node((v, side, i))
                cap = comb(n,i) * numer**i * (denom-numer)**(n-i) * denom**n
                a,b = (source,k) if side == 0 else (k,sink)
                arc(a,b,cap)
    for v,u in edges:
        for i in range(n+1):
            for j in range(n-i+1):
                cap = comb(n,i)*comb(n-i,j)*numer**(i+j)*(denom-numer)**(2*n-i-j)
                arc(ids[v,0,i],ids[u,1,j],cap)
    value = 0
    while True:
        level = {source: 0}
        todo = deque([source])
        while todo:
            u = todo.popleft()
            for v, _, capacity in graph[u]:
                if capacity and v not in level:
                    level[v] = level[u]+1
                    todo.append(v)
        if sink not in level:
            break
        current = [0]*len(graph)

        def send():
            path = []
            u = source
            while u != sink:
                if current[u] == len(graph[u]):
                    if not path:
                        return 0
                    u, _ = path.pop()
                    current[u] += 1
                    continue
                v, _, cap = graph[u][current[u]]
                if cap and level.get(v, -1) == level[u]+1:
                    path.append((u,current[u]))
                    u = v
                else:
                    current[u] += 1
            pushed = min(graph[k][j][2] for k,j in path)
            for k,j in path:
                v, back, _ = graph[k][j]
                graph[k][j][2] -= pushed
                graph[v][back][2] += pushed
            return pushed
        while True:
            pushed = send()
            if not pushed:
                break
            value += pushed
    return F(value,scale)


def miss_exact(edges, n, p):
    # Inclusion–exclusion twice, first over missed edges, then within one row.
    m = len(edges)
    avoid = []
    for mask in range(1 << m):
        val = F(0)
        subset = mask
        while True:
            vertices = {v for i,e in enumerate(edges) if subset >> i & 1 for v in e}
            val += (-1)**bin(subset).count('1') * p**len(vertices)
            if not subset:
                break
            subset = (subset-1)&mask
        avoid.append(val)
    return sum((-1)**(bin(mask).count('1')+1) * avoid[mask]**n for mask in range(1,1<<m))


def bern_kl(u,p):
    if u == p:
        return 0.0
    return u*log(u/p)+(1-u)*log((1-u)/(1-p))


def graph_constant(a,q,minimum=None):
    p = 1/q if minimum is None else float(minimum)
    b, c = -log1p(-p), -log1p(-p*p)
    anchor = p/(1+p)
    if a >= bern_kl(anchor,p)/c:
        return 1/c
    if a <= 0:
        return 1/(p*b)
    lo,hi = anchor,p
    for _ in range(62):
        u=(lo+hi)/2
        d=bern_kl(u,p)
        if d/(d+b*u) > a:
            lo=u
        else:
            hi=u
    u=(lo+hi)/2
    return 1/(bern_kl(u,p)+b*u)


def peel(edges,q,minimum=None):
    adj=defaultdict(set)
    for u,v in edges:
        adj[u].add(v)
        adj[v].add(u)
    heap=[(-len(nb),v) for v,nb in adj.items()]
    heapq.heapify(heap)
    buckets=defaultdict(lambda:[0,0])
    while heap:
        neg,u=heapq.heappop(heap)
        d=-neg
        if d!=len(adj[u]) or not d:
            continue
        bucket=buckets[d.bit_length()-1]
        bucket[0]+=d
        bucket[1]+=1
        for v in adj[u]:
            adj[v].remove(u)
            heapq.heappush(heap,(-len(adj[v]),v))
        adj[u].clear()
    assert sum(s for s,h in buckets.values())==len(edges)
    return max((log(s)*graph_constant(log(h)/log(s),q,minimum) for s,h in buckets.values() if s>1),default=0.),dict(buckets)


def verify():
    cases = {'matching':[(0,1),(2,3)], 'star':[(0,1),(0,2)],
             'path':[(0,1),(1,2)], 'triangle':[(0,1),(0,2),(1,2)],
             'rank3_shared_pair':[(0,1,2),(1,2,3)],
             'rank3_shared_vertex':[(0,1,2),(2,3,4)]}
    count=0
    vals={}
    for name, edges in cases.items():
        p=F(1,3)
        results=[]
        for n in range(0, (4 if len(edges[0])==2 else 3)):
            val=projection_lp(edges,n,p)
            missed=miss_exact(edges,n,p)
            assert missed <= val <= len(edges)*(1-p**len(edges[0]))**n
            if len(edges[0])==2:
                assert graph_flow(edges,n,p)==val
            if results:
                assert val<=F(results[-1]['packing'])
            results.append({'n':n,'packing':str(val),'miss':str(missed)})
            count+=1
        vals[name]=results
    for p in [F(1,2),F(2,7)]:
        for n in [1,2,3]:
            assert graph_flow(cases['triangle'],n,p)==projection_lp(cases['triangle'],n,p)
            count+=1
    # A negative control catches the unsafe replacement of dependent events by independent ones.
    assert miss_exact(cases['star'],2,F(1,3)) != miss_exact(cases['matching'],2,F(1,3))
    examples={}
    for d in [8,32,128,512]:
        twin=[(0,i) for i in range(2,2+d)]+[(1,i) for i in range(d+2,2*d+2)]
        mixed=[(0,i) for i in range(1,d+1)]+[(d+1+2*i,d+2+2*i) for i in range(d)]
        for name, graph in [('two_stars',twin),('star_and_matching',mixed)]:
            val,buckets=peel(graph,3)
            examples[name+'_'+str(2*d)]={'scale':round(val,8),'buckets':buckets}
    for q in [2,3,4,8,64]:
        k=[graph_constant(x/200,q) for x in range(201)]
        assert all(b+1e-10>=a for a,b in zip(k,k[1:]))
        p=1/q
        assert 2*bern_kl(p*(1-p),p)<-log1p(-p*p)
    for i in range(1,501):
        p=i/1000
        assert 2*bern_kl(p*(1-p),p)<-log1p(-p*p)
    return {'exact_lp_cases':count,'fixtures':vals,'peeling':examples,'biased_marginal_points':500}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--edges',help='JSON array of graph edges on integer vertices, e.g. [[0,1],[1,2]]')
    parser.add_argument('--q',type=int,default=3)
    parser.add_argument('--min-prob',type=F,help='common per-site minimum, as a positive fraction <= 1/q')
    parser.add_argument('--rounds',type=int,help='also compute the exact finite flow bound')
    args=parser.parse_args()
    if args.edges:
        ed=[tuple(sorted(e)) for e in json.loads(args.edges)]
        if not ed or len(set(ed))!=len(ed) or any(len(e)!=2 or e[0]==e[1] for e in ed) or args.q<2 or (args.rounds is not None and args.rounds<0):
            parser.error('supply a nonempty simple graph, q >= 2, and nonnegative rounds')
        p=F(1,args.q) if args.min_prob is None else args.min_prob
        if not 0<p<=F(1,args.q):
            parser.error('min-prob must lie in (0,1/q]')
        scale,buckets=peel(ed,args.q,p)
        result={'edges':len(ed),'first_order':scale,'degree_buckets':buckets}
        if args.rounds is not None:
            value=graph_flow(ed,args.rounds,p)
            result.update(packing=str(value), single_pattern_failure_upper=str(min(F(1),value)),
                          all_patterns_failure_upper=str(min(F(1),args.q**2*value)))
    else:
        result=verify()
    print(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True))

