'use strict';
// Standalone finite checks for the all-site proofs in MANUSCRIPT.pdf.
const assert = require('node:assert/strict');

const limit = 81;
const choose = [[1n]];
for (let n = 1; n <= limit; n++) {
  choose.push(Array.from({length: n + 1}, (_, j) =>
    (choose[n - 1][j - 1] || 0n) + (choose[n - 1][j] || 0n)));
}
function binom(n, j) { return choose[n][j] || 0n; }
function middle(n) { return binom(n, Math.floor(n / 2)); }
function tailCount(s, r, a, t) {
  let count = 0n;
  for (let j = a; j <= Math.min(s, t); j++) count += binom(s, j) * binom(r, t - j);
  return count;
}
function chainBoundChecks() {
  let checked = 0;
  for (let k = 3; k <= limit; k++) {
    const d = Math.floor(k / 2), B = middle(k);
    for (let a = 1; a < k; a++) for (let b = 1; a + b <= k; b++) {
      const s = a + b, r = k - s;
      const D = BigInt(r + 1) * binom(s, a);
      if (k % 2 === 0) assert.ok(B >= D);
      else {
        const H = tailCount(s, r, a, d) + tailCount(s, r, a, d + 1);
        assert.ok(BigInt(d) * B + H >= BigInt(d + 1) * D);
      }
      checked++;
    }
  }
  return checked;
}

// Count hit events directly in every permutation, without using tailCount.
function permutationChecks(k) {
  const d = (k - 1) / 2;
  const types = [];
  for (let a = 1; a < k; a++) for (let b = 1; a + b <= k; b++)
    types.push({a, b, hits: [0n, 0n, 0n]});
  const order = [], used = Array(k).fill(false);
  let total = 0n;
  function visit() {
    if (order.length !== k) {
      for (let i = 0; i < k; i++) if (!used[i]) {
        used[i] = true; order.push(i); visit(); order.pop(); used[i] = false;
      }
      return;
    }
    total++;
    for (const {a, b, hits} of types) {
      const chains = [order, order.slice(0, d), order.slice(d).reverse()];
      for (let h = 0; h < chains.length; h++) {
        let seenA = 0;
        for (const i of chains[h]) {
          if (i >= a && i < a + b) break;
          if (i < a && ++seenA === a) { hits[h]++; break; }
        }
      }
    }
  }
  visit();
  for (const {a, b, hits} of types) {
    const s = a + b, r = k - s;
    assert.equal(hits[0] * binom(s, a), total);
    for (const [h, t] of [[1, d], [2, d + 1]])
      assert.equal(hits[h] * binom(s, a) * binom(k, t), total * tailCount(s, r, a, t));
    assert.ok((BigInt(d) * hits[0] + hits[1] + hits[2]) * middle(k) >=
      total * BigInt((d + 1) * (r + 1)));
  }
  return {colors: k, permutations: Number(total), types: types.length};
}

function subsets(n, size, containsFirst) {
  const result = [];
  for (let mask = 0; mask < 2 ** n; mask++) {
    if (containsFirst && !(mask & 1)) continue;
    let count = 0;
    for (let w = mask; w; w &= w - 1) count++;
    if (count === size) result.push(mask);
  }
  return result;
}
function makeSettings(k, symmetric) {
  const d = Math.floor(k / 2);
  const paired = symmetric ? k % 2 === 1 : k % 2 === 0;
  const productRows = paired ? k - 1 : k;
  const size = symmetric || paired ? d : d + 1;
  const labels = subsets(productRows, size, symmetric).flatMap(m => paired ? [m, m] : [m]);
  const n = labels.length, bit = i => 1n << BigInt(i);
  const settings = Array.from({length: productRows}, (_, c) =>
    labels.map((mask, i) => mask & (1 << c) ? {x:bit(i), z:0n} : {x:0n, z:bit(i)}));
  if (paired) settings.push(labels.map((_, i) => ({x:bit(i), z:bit(i ^ 1)})));
  return {n, settings};
}
function words(n, symmetric) {
  const list = [];
  for (let i = 0; i < n; i++) {
    const a = 1n << BigInt(i);
    list.push({x:a, z:0n}, {x:0n, z:a});
    for (let j = i + 1; j < n; j++) {
      const b = 1n << BigInt(j);
      list.push({x:a | b, z:0n}, {x:a, z:b}, {x:b, z:a});
      if (symmetric) list.push({x:0n, z:a | b});
    }
  }
  return list;
}
function anticommutes(p, q) {
  let bits = (p.x & q.z) ^ (q.x & p.z), odd = false;
  while (bits) { odd = !odd; bits &= bits - 1n; }
  return odd;
}
function verifySettings(k, symmetric) {
  const {n, settings} = makeSettings(k, symmetric);
  assert.equal(BigInt(n), middle(symmetric ? k - 1 : k));
  assert.equal(settings.length, k);
  const packed = p => p.x | (p.z << BigInt(n));
  const reduce = (w, basis) => {
    for (const row of basis) if ((w ^ row) < w) w ^= row;
    return w;
  };
  const bases = settings.map(generators => {
    const basis = [];
    for (const [i, p] of generators.entries()) {
      for (const q of generators.slice(0, i)) assert.equal(anticommutes(p, q), false);
      const row = reduce(packed(p), basis);
      assert.notEqual(row, 0n);
      basis.push(row); basis.sort((u, v) => u > v ? -1 : 1);
    }
    assert.equal(basis.length, n);
    return basis;
  });
  const targets = words(n, symmetric);
  for (const p of targets) assert.ok(bases.some(b => reduce(packed(p), b) === 0n));
  return {k, family: symmetric ? 'XX,XZ,ZX,ZZ' : 'XX,XZ,ZX', sites:n, covered:targets.length};
}

// Independent exact graph-color search on the actual Pauli words.
function admitsColors(neighbors, k, counter) {
  const coloring = Array(neighbors.length).fill(-1);
  function visit(assigned, usedColors) {
    counter.nodes++;
    if (assigned === coloring.length) return true;
    let best = -1, bestColors, bestScore = -1;
    for (let i = 0; i < coloring.length; i++) if (coloring[i] < 0) {
      const blocked = new Set();
      for (const j of neighbors[i]) if (coloring[j] >= 0) blocked.add(coloring[j]);
      if (blocked.size === k) return false;
      const score = blocked.size * (1 + coloring.length) + neighbors[i].length;
      if (score > bestScore) { best = i; bestColors = blocked; bestScore = score; }
    }
    for (let c = 0; c < Math.min(k, usedColors + 1); c++) if (!bestColors.has(c)) {
      coloring[best] = c;
      if (visit(assigned + 1, Math.max(c + 1, usedColors))) return true;
    }
    coloring[best] = -1;
    return false;
  }
  return visit(0, 0);
}
function exactSmall(n, symmetric) {
  const items = words(n, symmetric);
  const neighbors = items.map(p => items.flatMap((q, j) => anticommutes(p, q) ? [j] : []));
  const counter = {nodes:0};
  let chi = 1;
  while (!admitsColors(neighbors, chi, counter)) chi++;
  return {n, symmetric, chi, searchNodes:counter.nodes};
}
// Independently form the full stabilizer group of each local/Bell setting
// and verify that its measured words give a legal arc color on 2n vertices.
function signedLiftCheck(n) {
  const used = Array(n).fill(false), generators = [], bit = i => 1n << BigInt(i);
  const pack = (x,z) => x | (z << BigInt(n));
  const axis = (i,s) => s ? pack(0n,bit(i)) : pack(bit(i),0n);
  let settings = 0;
  function visit() {
    const i = used.indexOf(false);
    if (i < 0) {
      settings++;
      const span = [0n];
      for (const g of generators) span.push(...span.map(p => p ^ g));
      const group = new Set(span);
      assert.equal(group.size, 2 ** n);
      const hasArc = (u,v) => {
        if (u === v) return false;
        const i = u >> 1, j = v >> 1;
        return group.has(i === j ? axis(i,u & 1) : axis(i,u & 1) ^ axis(j,1 - (v & 1)));
      };
      for (let v = 0; v < 2*n; v++) for (let u = 0; u < 2*n; u++) if (hasArc(u,v))
        for (let w = 0; w < 2*n; w++) if (w !== u) assert.ok(!hasArc(v,w));
      return;
    }
    used[i] = true;
    for (const a of [0,1]) { generators.push(axis(i,a)); visit(); generators.pop(); }
    for (let j = i + 1; j < n; j++) if (!used[j]) {
      used[j] = true;
      for (const b of [0,1]) {
        generators.push(axis(i,0) ^ axis(j,b), axis(i,1) ^ axis(j,1-b));
        visit(); generators.pop(); generators.pop();
      }
      used[j] = false;
    }
    used[i] = false;
  }
  visit();
  return {sites:n,settings};
}
const inequalities = chainBoundChecks();
const permutations = [3, 5, 7].map(permutationChecks);
const constructive = [];
for (let k = 3; k <= 8; k++) for (const symmetric of [false, true])
  constructive.push(verifySettings(k, symmetric));
const exact = [];
const expectedA = [2, 3, 3, 4, 4, 4], expectedS = [2, 3, 4, 5, 5, 5];
for (const symmetric of [false, true]) for (let n = 1; n <= 6; n++) {
  const entry = exactSmall(n, symmetric);
  assert.equal(entry.chi, (symmetric ? expectedS : expectedA)[n - 1]);
  exact.push(entry);
}
const signedLift = [2,3,4,5].map(signedLiftCheck);
console.log(JSON.stringify({status:'PASS', throughColors:limit, inequalities, permutations, constructive, exact, signedLift}, null, 2));
