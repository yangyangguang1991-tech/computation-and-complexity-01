'use strict';
/*
Run: node verify_binary_slice.cjs
Only the standard library is needed. Output is a single JSON document.

Conditional classification. Start from 256 distinct quaternary words of
length 17, strength 3, any distinct pair agreeing in 1 or 5 positions.
Assume ONE symbol slice in ONE coordinate has binary affine rank 6 after
identifying symbols with F_2^2. This is invariant under all symbol
permutations since AGL(2,2) = S_4. No other slice is assumed additive.

Puncture the fixed coordinate, called infinity. The chosen slice S is a
64-word binary affine space, which we translate to a linear space. It is
an OA of strength 2. Two different rows have 0 or 4 agreements. There
are 3 rows disjoint from each row by counting its 16*15 agreements.
For clarity, if A is the disjointness adjacency matrix, the centered
one-hot Gram matrix (each symbol has inner products 4*delta-1) equals
48 I - 16 A. Strength 2 gives nonzero eigenvalues 64: each of the 16
columns gives an orthogonal 3-dimensional space, with each symbol used
16 times. Squaring the Gram matrix gives A^2 = 2 A + 3 I. Thus the
disjointness graph is a union of K4. The K4 containing zero is a binary
plane (all 4 symbols appear in each position, so the four rows XOR to 0).
Independent linear symbol changes make this plane the constant words.

The 4-dimensional subspace with symbol 0 at the first finite position
has parameter b in V=F_2^4. Its column maps are (b.x,b.y). For nonzero b
this word agrees with each constant word 4 times, as it is not in the
constant K4. Hence the 16 column values x, y and x+y each run through V
by Fourier inversion. Index the columns by x, set y=T(x), z=x+y, with
T(0)=0. T and I+T must be permutations. Do NOT assume T is linear.

An outside word is (f(x),g(y)). Define h(z)=f(x)+g(y). Against the four
constant shifts of any fixed b row it has agreement counts 1,5,5,5.
Fourier inversion on F_2^2 is equivalent to W_f(b),W_g(b),W_h(b) all
being +/-4 with product -64. Translate by S to give a representative of
each possible coset: set all three constant terms to zero, then remove
the linear part of f by adding the same linear form to f,g,h. This is
unique. Actual occupied subsets need not be whole cosets.
*/
const assert = require('node:assert/strict');
const { createHash } = require('node:crypto');
const range = n => Array.from({length:n}, (_,i) => i);
const V = range(16), U = range(64);
const bit = (v,i) => (v >>> i) & 1;
const weight = new Uint8Array(65536);
for (let m=1; m<65536; ++m) weight[m] = weight[m>>>1] + (m & 1);
const dot = (a,b) => weight[a & b] & 1;
const table = fn => V.reduce((m,x) => m | (fn(x) << x), 0);
const L = V.map(b => table(x => dot(x,b)));
const walsh = (f,b) => 16 - 2*weight[f ^ L[b]];
const linearPart = f => [1,2,4,8].reduce((a,x) => a | (x*bit(f,x)), 0);
const pairMasks = [3,5,9,6,10,12];
const Q = U.map(i => table(x => pairMasks.reduce((r,p,j) =>
    r ^ (bit(i,j) & Number((x & p) === p)), 0)));

// Exhaust all 2^16 Boolean tables. Quadraticity is checked, not assumed.
const bent = [];
for (let f=0; f<65536; ++f) {
    if (!V.every(b => Math.abs(walsh(f,b)) === 4)) continue;
    const normalized = (f & 1) ? (f ^ 65535) : f;
    const lin = linearPart(normalized);
    const i = Q.indexOf(normalized ^ L[lin]);
    assert(i >= 0);
    bent.push({f,i,lin,W:V.map(b => walsh(f,b))});
}
const vanishing = bent.filter(x => !(x.f & 1));
const homogeneous = vanishing.filter(x => x.lin === 0);
assert.deepEqual([bent.length,vanishing.length,homogeneous.length],[896,448,28]);

// Enumerate all 28 * 448 * 448 triples, including an independent h.
const triples = [];
const tripleKey = (f,g,h) => [f,g,h].join(',');
const byTables = new Map();
let inspected = 0;
for (const F of homogeneous) for (const G of vanishing) for (const H of vanishing) {
    ++inspected;
    let ok = true;
    for (let b=0; b<16; ++b) if (F.W[b]*G.W[b]*H.W[b] !== -64) {
        ok = false;
        break;
    }
    if (!ok) continue;
    assert.equal(H.i,F.i ^ G.i);
    const id = (F.i << 14) | (G.i << 8) | (G.lin << 4) | H.lin;
    const [f,g,h] = [F.f,G.f,H.f];
    // allowed[x] is the bit set of possible y=T(x).
    const allowed = V.map(x => table(y => 1 ^ bit(f,x) ^ bit(g,y) ^ bit(h,x^y)));
    triples.push({id,f,g,h,allowed});
    byTables.set(tripleKey(f,g,h),id);
}
triples.sort((a,b) => a.id - b.id);
const anchor = triples[0];
assert.equal(triples.length,2016);
assert.equal(byTables.size,triples.length);
assert.equal(new Set(triples.map(c => c.id)).size,triples.length);
assert.equal(anchor.id,202331);

// Simultaneously change the coordinates of x,y,z. This conjugates T by
// an invertible binary matrix and permutes b in the description of S.
// After substituting, normalize again by removing f's new linear part.
// Every outer coset can therefore be used as the fixed anchor.
const images = new Set();
let matrices = 0;
for (const a of V) for (const b of V) for (const c of V) for (const d of V) {
    const M = V.map(x => (x&1 ? a : 0) ^ (x&2 ? b : 0) ^
                         (x&4 ? c : 0) ^ (x&8 ? d : 0));
    if (new Set(M).size !== 16) continue;
    ++matrices;
    const transform = f => table(x => bit(f,M[x]));
    const f = transform(anchor.f), g = transform(anchor.g), h = transform(anchor.h);
    const remove = L[linearPart(f)];
    const key = tripleKey(f^remove,g^remove,h^remove);
    assert(byTables.has(key));
    images.add(byTables.get(key));
}
assert.equal(matrices,20160);
assert.equal(images.size,triples.length);

// A coset cannot occupy two different outer layers, since differences
// in S have 0 or 4 agreements on finite positions, not 1 or 5.
// At least three cosets occur. Searching for the anchor and ANY second
// coset is necessary, and is deliberately weaker than extendibility.
const search = new Map();
const hex = T => T.map(y => y.toString(16)).join('');
let nodes = 0, leaves = 0, successfulPartners = 0;
for (const second of triples.slice(1)) {
    const mask = V.map(x => anchor.allowed[x] & second.allowed[x]);
    const T = [0];
    const oldLeaves = leaves;
    assert(mask[0] & 1);
    // At depth x the partial injection covers 0,...,x-1. The second
    // bitmask enforces injectivity of x -> x+T(x) independently of T.
    function visit(x, usedY, usedZ) {
        ++nodes;
        if (x === 16) {
            ++leaves;
            const key = hex(T);
            if (!search.has(key)) search.set(key,{T:T.slice(),partners:new Set()});
            const partners = search.get(key).partners;
            assert(!partners.has(second.id));
            partners.add(second.id);
            return;
        }
        for (let choices=mask[x] & ~usedY; choices; choices &= choices-1) {
            const yBit = choices & -choices;
            const y = 31 - Math.clz32(yBit), zBit = 1 << (x^y);
            if (usedZ & zBit) continue;
            T[x] = y;
            visit(x+1, usedY | yBit, usedZ | zBit);
        }
    }
    visit(1,1,1);
    if (leaves > oldLeaves) ++successfulPartners;
}
assert.deepEqual([successfulPartners,leaves,search.size],[197,432,96]);

// Direct symbol comparisons, independent of the Walsh implementation.
// s = 4*b + a is the shift (constant symbol a, binary functional b).
const slice = T => U.map(s => V.map(x =>
    (s&3) ^ dot(x,s>>>2) ^ (dot(T[x],s>>>2)<<1)));
const xor = (a,b) => a.map((x,i) => x ^ b[i]);
const agree = (a,b) => a.reduce((r,x,i) => r + Number(x === b[i]), 0);
const cross = n => n === 1 || n === 5;
const rowsOf = (rep,S) => S.map(s => xor(rep,s));
const summary = new Map(), survivors = [];
for (const [key,{T,partners}] of search) {
    assert.equal(new Set(T).size,16);
    assert.equal(new Set(V.map(x => x ^ T[x])).size,16);
    // Recompute all possible representatives directly from truth tables.
    const E = triples.filter(c => V.every(x =>
        (bit(c.f,x) ^ bit(c.g,T[x])) === bit(c.h,x^T[x])));
    assert.deepEqual(new Set(E.map(c => c.id)),new Set([anchor.id,...partners]));
    assert.equal(E[0].id,anchor.id);
    const S = slice(T);
    const reps = E.map(c => V.map(x => bit(c.f,x) | (bit(c.g,T[x])<<1)));
    const cosets = reps.map(r => rowsOf(r,S));
    assert.equal(new Set(cosets.flat().map(w => w.join(''))).size,64*E.length);
    assert(reps.every(r => S.every(s => cross(agree(r,s)))));
    // P[i][j] = {s in S: rep_i and rep_j+s agree 1 or 5 times}.
    const P = reps.map(r => cosets.map(C =>
        new Set(U.filter(s => cross(agree(r,C[s]))))));
    const total = P.map(row => row.reduce((z,p) => z+p.size,0));
    const stab = P.map(row => U.filter(d => row.every(p => {
        for (const s of p) if (!p.has(s^d)) return false;
        return true;
    })).length);
    const sizes = P.map(row => row.map(p => p.size).filter(Boolean).sort((a,b)=>a-b));
    for (let i=0; i<E.length; ++i) {
        assert.equal(P[i][i].size,0);
        assert.equal(total[i],total[0]);
        assert.equal(stab[i],stab[0]);
        assert.deepEqual(sizes[i],sizes[0]);
    }
    // If rep_i+u occurs, the other two outer layers must use 128
    // different rows, all in the disjoint union of rep_j + u + P[i][j].
    // With total=128 this union is forced. Two occupied shifts u,v in
    // coset i give the same two layers (coset i has a unique layer).
    // Thus u+v stabilizes every P[i][j], so occupancy of i <= stab[i].
    // Every nonempty forced j is itself occupied. If |P[i][j]| exceeds
    // stab[j], there is a contradiction. This uses no assumed closure
    // of any outside layer under translations by S.
    let verdict;
    if (total[0] < 128) {
        verdict = 'too_few_rows';
    } else {
        assert.equal(total[0],128);
        if (P[0].some((p,j) => p.size > stab[j])) {
            verdict = 'forced_occupancy_exceeds_stabilizer';
        } else {
            verdict = 'survives';
            survivors.push({T,E,S,cosets,P});
        }
    }
    const row = {cosets:E.length,nonempty_shift_sizes:sizes[0],
        eligible_rows:total[0],stabilizer_order:stab[0],verdict};
    const tag = JSON.stringify(row);
    if (!summary.has(tag)) summary.set(tag,{maps:0,...row});
    ++summary.get(tag).maps;
}
const classes = [...summary.values()].sort((a,b) => b.maps-a.maps);
assert.deepEqual(classes.map(row => row.maps),[60,20,15,1]);
assert.equal(survivors.length,1);

// For the only survivor, two full cosets in the other two layers are
// forced by the anchor. Either partner in turn forces the full anchor
// coset. Hence all three outer layers are uniquely determined up to
// their labels. Verify an explicit identification with an elliptic code.
const {T,E,S,cosets,P} = survivors[0];
assert.equal(hex(T),'0231cefd46758ab9');
assert(V.every(x => V.every(y => T[x^y] === (T[x]^T[y]))));
assert(V.every(x => T[T[x]] === (T[x]^x)));
const occupied = [0,...P[0].flatMap((p,i) => p.size ? [i] : [])];
assert.equal(occupied.length,3);
for (const i of occupied) for (const j of occupied)
    assert.equal(P[i][j].size, i===j ? 0 : 64);

// F4={0,1,w,1+w} coded by {0,1,2,3}, w^2=w+1.
// The column labels (X,Y) are two independent symbols from S.
const timesW = [0,2,3,1];
const mul = (a,b) => (a&1 ? b : 0) ^ (a&2 ? timesW[b] : 0);
const X = S[4], Y = S[16];
assert.equal(new Set(V.map(i => 4*X[i]+Y[i])).size,16);
const R = V.map(i => mul(2,mul(X[i],X[i])) ^ mul(3,mul(X[i],Y[i])) ^
                     mul(2,mul(Y[i],Y[i])));
assert.equal(R.filter(x => x===0).length,1);
const layerKey = words => words.map(w => w.join('')).sort().join('|');
const found = new Map([[layerKey(S),null]]);
for (const i of occupied) found.set(layerKey(cosets[i]),E[i].id);
assert.equal(found.size,4);
const labels = [], words = [], F4 = range(4);
for (const t of F4) {
    const layer = [];
    for (const a of F4) for (const b of F4) for (const c of F4) {
        const r = V.map(i => a ^ mul(b,X[i]) ^ mul(c,Y[i]) ^ mul(t,R[i]));
        layer.push(r);
        words.push([t,...r]);
    }
    const key = layerKey(layer);
    assert(found.has(key));
    labels.push(found.get(key));
    found.delete(key);
}
assert.equal(found.size,0);

// Final independent checks of the reconstructed code.
const pairs = {1:0,5:0};
for (let i=0; i<256; ++i) for (let j=0; j<i; ++j) {
    const n = agree(words[i],words[j]);
    assert(cross(n));
    ++pairs[n];
}
let projections = 0;
for (let i=0; i<17; ++i) for (let j=i+1; j<17; ++j) for (let k=j+1; k<17; ++k) {
    const counts = new Uint16Array(64);
    for (const w of words) ++counts[16*w[i]+4*w[j]+w[k]];
    assert(counts.every(n => n===4));
    ++projections;
}
const digest = createHash('sha256').update([...search.keys()].sort().join('\n')).digest('hex');
console.log(JSON.stringify({
    status:'ok',
    scope:'One quaternary symbol slice has binary affine rank 6',
    truth_tables:65536,bent:bent.length,vanishing_bent:vanishing.length,
    homogeneous_bent:homogeneous.length,inspected_triples:inspected,
    normalized_triples:triples.length,anchor:anchor.id,
    gl4_matrices:matrices,anchor_orbit:images.size,
    partners_tried:triples.length-1,partners_with_maps:successfulPartners,
    search_nodes:nodes,partner_map_pairs:leaves,distinct_maps:search.size,
    sha256_sorted_hex_maps_joined_by_lf:digest,classes,
    survivor:{T:hex(T),linear:true,T_squared_plus_T_plus_I_zero:true,
        coset_ids_by_infinity_symbol:labels,form_coefficients:[2,3,2],
        unordered_pairs_by_agreement:pairs,triples_checked:projections,
        projection_multiplicity:4}
},null,2));

