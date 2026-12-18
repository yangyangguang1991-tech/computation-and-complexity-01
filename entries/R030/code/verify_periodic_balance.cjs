"use strict";

const {makeUniverse, completionTable} = require("./balance_partitions.cjs");
const {windowGraph, inverse, compose} = require("./balance_windows.cjs");

function vertexOrder(size, seed) {
  const vertices = Array.from({length: size}, (_, i) => i);
  for (let i = size - 1; i > 0; i--) {
    seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
    const j = seed % (i + 1);
    [vertices[i], vertices[j]] = [vertices[j], vertices[i]];
  }
  const rank = new Int32Array(size);
  vertices.forEach((v, i) => { rank[v] = i; });
  return {vertices, rank};
}

// Layer d lists the allowed vertices at exactly d transitions from s.
function reach(s, order, minimum, arcs, limit) {
  const layers = [new Uint8Array(arcs.length)];
  layers[0][s] = 1;
  let frontier = [s];
  for (let d = 1; d <= limit; d++) {
    const marks = new Uint8Array(arcs.length), next = [];
    for (const v of frontier) for (const {to} of arcs[v]) {
      if (order[to] >= minimum && !marks[to]) {
        marks[to] = 1;
        next.push(to);
      }
    }
    layers.push(marks);
    frontier = next;
  }
  return layers;
}

function cosetKey(p, group) {
  if (p.length !== 12) throw Error("This exact base-12 encoding is for twelve rows");
  let best = Number.MAX_SAFE_INTEGER;
  for (const h of group) {
    let value = 0;
    for (let i = 0; i < p.length; i++) value = value * 12 + p[h[i]];
    best = Math.min(best, value);
  }
  return best;
}

function testRing(q, columns) {
  for (let i = 0; i < columns.length; i++) for (let d = 1; d <= 5; d++) {
    if (!q.compatible(columns[i], columns[(i + d) % columns.length])) throw Error("Invalid positive control");
  }
}

function splitSearch(g, q, length) {
  const order = vertexOrder(g.starts.length, 487173);
  const identity = Array.from({length: g.rows}, (_, i) => i);
  const middle = Math.floor(length / 2);
  const result = {n: length, starts: 0, eligible: 0, leaves: 0, visits: 0, columns: null};
  for (const [minimum, s] of order.vertices.entries()) {
    result.starts++;
    const toStart = reach(s, order.rank, minimum, g.backward, length);
    if (!toStart[length][s]) continue;
    result.eligible++;
    const fromStart = reach(s, order.rank, minimum, g.forward, length);
    const left = new Map(), path = [];
    function walk(v, p, depth, stop, arcs, closing, record, handle) {
      result.visits++;
      if (record) path.push(q.transform(g.starts[v][0], inverse(p)));
      if (depth === stop) {
        result.leaves++;
        if (handle(v, cosetKey(p, g.automorphisms[v]))) return true;
      } else {
        for (const edge of arcs[v]) if (order.rank[edge.to] >= minimum && closing[length-depth-1][edge.to]) {
          if (walk(edge.to, compose(p, edge.pull), depth+1, stop, arcs, closing, record, handle)) return true;
        }
      }
      if (record) path.pop();
      return false;
    }
    walk(s, identity, 0, middle, g.forward, toStart, false, (v, key) => {
      if (!left.has(v)) left.set(v, new Set());
      left.get(v).add(key);
      return false;
    });
    let match;
    const hit = walk(s, identity, 0, length-middle, g.backward, fromStart, true, (v, key) => {
      if (!left.get(v)?.has(key)) return false;
      match = [v, key];
      return true;
    });
    if (!hit) continue;
    const right = path.slice();
    path.length = 0;
    if (!walk(s, identity, 0, middle, g.forward, toStart, true, (v, k) => v === match[0] && k === match[1])) {
      throw Error("Failed to reconstruct a meeting");
    }
    const columns = path.concat(right.slice(1, -1).reverse());
    if (columns.length !== length) throw Error("Wrong reconstructed length");
    testRing(q, columns);
    result.columns = columns.map(i => q.words[i]);
    break;
  }
  return result;
}

// Independently walk only forward. Suffix pruning tracks the three marked
// source rows separately. A surviving complete walk is checked on all twelve
// literal rows of every initial column, without using a meet or coset key.
function forwardSearch(g, q, length) {
  const order = vertexOrder(g.starts.length, 9107202), marked = [0,1,2];
  const incoming = Array.from({length:g.starts.length}, () => []);
  for (const [from, edges] of g.forward.entries()) for (const edge of edges) {
    incoming[edge.to].push({from, pull:edge.pull});
  }
  function preimage(bits, pull) {
    let answer = 0;
    while (bits) {
      const bit = bits & -bits;
      answer |= 1 << pull[31 - Math.clz32(bit)];
      bits ^= bit;
    }
    return answer;
  }
  const report = {n:length, eligible:0, visits:0, complete:0, found:false};
  for (const [minimum, s] of order.vertices.entries()) {
    const allowed = reach(s, order.rank, minimum, g.backward, length);
    if (!allowed[length][s]) continue;
    const startBits = marked.map(r => g.automorphisms[s].reduce((a,p) => a | (1 << p[r]), 0));
    const layers = [new Map([[s,startBits]])];
    for (let h = 1; h <= length; h++) {
      const next = new Map();
      for (const [v, masks] of layers[h-1]) for (const {from, pull} of incoming[v]) {
        if (order.rank[from] < minimum) continue;
        let entry = next.get(from);
        if (!entry) { entry = [0,0,0]; next.set(from, entry); }
        for (let j = 0; j < marked.length; j++) entry[j] |= preimage(masks[j], pull);
      }
      layers.push(next);
    }
    function admits(bits, a, b, c) {
      return bits && (bits[0] & (1<<a)) && (bits[1] & (1<<b)) && (bits[2] & (1<<c));
    }
    if (!admits(layers[length].get(s), ...marked)) continue;
    report.eligible++;
    const chain = [], source = g.starts[s];
    function walk(v, depth, a, b, c) {
      report.visits++;
      if (depth === length) {
        report.complete++;
        const p = Array.from({length:g.rows}, (_,i) => i);
        for (const step of chain) for (let j = 0; j < p.length; j++) p[j] = step[p[j]];
        return v === s && source.every(col => q.transform(col, p) === col);
      }
      const target = layers[length-depth-1];
      for (const e of g.forward[v]) {
        const h = e.push, x = h[a], y = h[b], z = h[c];
        if (order.rank[e.to] < minimum || !admits(target.get(e.to), x, y, z)) continue;
        chain.push(h);
        if (walk(e.to, depth+1, x, y, z)) return true;
        chain.pop();
      }
      return false;
    }
    if (walk(s, 0, ...marked)) { report.found = true; break; }
  }
  return report;
}

function run(audit) {
  const q = makeUniverse(12), graph = windowGraph(q);
  const forbidden = [15,16,17,22,23,29], positive = [6,7,12,13,14,18];
  const out = {four_face_11:completionTable(makeUniverse(11),5), six_face_12:completionTable(q,7),
               ordered_starts:graph.starts.length, arcs:graph.transitions, closure:{}};
  for (const n of [...forbidden,...positive]) {
    const result = splitSearch(graph,q,n);
    if (Boolean(result.columns) !== positive.includes(n)) throw Error("Unexpected cycle length " + n);
    out.closure[n] = result;
  }
  if (audit) {
    out.forward = {};
    for (const n of [6,7,15,22,29]) {
      const res = forwardSearch(graph,q,n);
      if (res.found !== positive.includes(n)) throw Error("Forward search disagrees at " + n);
      out.forward[n] = res;
    }
  }
  return out;
}

if (require.main === module) console.log(JSON.stringify(run(process.argv.includes("--audit")), null, 2));
module.exports = {run};
