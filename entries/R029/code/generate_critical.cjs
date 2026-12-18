'use strict';

// Generate one representative of each simple graph through n=9. Restore a
// minimum-degree vertex to obtain every possible noncomplete critical graph on 10.
// This file has no data or package dependencies.
const fs = require('node:fs');
const {bitCount} = require('./check_covering.cjs');
const counts = Array.from({length: 2048}, (_, i) => bitCount(i));

function appendVertex(graph, mask) {
  return graph.map((row, i) => row | (((mask >> i) & 1) << graph.length)).concat(mask);
}

function canColour(graph, k) {
  const n = graph.length;
  const vertices = Array.from({length: n}, (_, i) => i).sort((a, b) => counts[graph[b]] - counts[graph[a]]);
  const classes = Array(k).fill(0);
  function assign(index, used) {
    if (index === n) return true;
    const v = vertices[index], bit = 1 << v;
    for (let c = 0; c < Math.min(k, used + 1); c++) {
      if (classes[c] & graph[v]) continue;
      classes[c] |= bit;
      const success = assign(index + 1, Math.max(c + 1, used));
      classes[c] ^= bit;
      if (success) return true;
    }
    return false;
  }
  return assign(0, 0);
}

function vertexTypes(graph) {
  return graph.map(mask => {
    const neighbourDegrees = [];
    for (let i = 0; i < graph.length; i++) {
      if (mask >> i & 1) neighbourDegrees.push(counts[graph[i]]);
    }
    return neighbourDegrees.sort((x, y) => x - y).join('');
  });
}

function isomorphic(g, h, types, otherTypes) {
  const n = g.length;
  const candidates = types.map(s => otherTypes.flatMap((t, i) => s === t ? [i] : []));
  const order = Array.from({length:n}, (_, i) => i).sort((i, j) => candidates[i].length - candidates[j].length);
  const image = [];
  function match(depth, used) {
    if (depth === n) return true;
    const v = order[depth];
    for (const w of candidates[v]) {
      if (used >> w & 1) continue;
      let compatible = true;
      for (let i = 0; i < depth; i++) {
        if (((g[v] >> order[i]) & 1) !== ((h[w] >> image[i]) & 1)) { compatible = false; break; }
      }
      if (!compatible) continue;
      image[depth] = w;
      if (match(depth + 1, used | 1 << w)) return true;
    }
    return false;
  }
  return match(0, 0);
}

function insertDistinct(buckets, graph) {
  const types = vertexTypes(graph);
  const key = types.slice().sort().join('/');
  const bucket = buckets.get(key) || [];
  for (const item of bucket) if (isomorphic(graph, item.graph, types, item.types)) return false;
  bucket.push({graph, types});
  buckets.set(key, bucket);
  return true;
}

function allChildren(parents) {
  const unique = new Map();
  for (const g of parents) {
    const minDegree = g.length ? Math.min(...g.map(row => counts[row])) : 0;
    // Any graph can be obtained by restoring a vertex of minimum degree.
    for (let mask = 0; mask < 1 << g.length; mask++) {
      const d = counts[mask];
      if (d > minDegree + 1 || g.some((r, i) => counts[r] + (mask >> i & 1) < d)) continue;
      insertDistinct(unique, appendVertex(g, mask));
    }
  }
  return [...unique.values()].flat().map(x => x.graph);
}

function everyEdgeCritical(graph, k) {
  for (let v = 0; v < graph.length; v++) for (let u = 0; u < v; u++) {
    if (!(graph[v] >> u & 1)) continue;
    const reduced = graph.slice();
    reduced[u] ^= 1 << v;
    reduced[v] ^= 1 << u;
    if (!canColour(reduced, k - 1)) return false;
  }
  return true;
}

function criticalChildren(parents, n) {
  const unique = new Map(), rows = [];
  for (const g of parents) {
    const degree = g.map(r => counts[r]), minDegree = Math.min(...degree);
    if (minDegree < 3 || canColour(g, 3)) continue;
    let parentChi = 4;
    while (!canColour(g, parentChi)) parentChi++;
    const k = parentChi + 1;
    if (k === n || minDegree + 1 < parentChi) continue;
    for (let m = 0; m < 1 << (n - 1); m++) {
      const d = counts[m];
      if (d < parentChi || d > minDegree + 1 || degree.some((b, i) => b + (m >> i & 1) < d)) continue;
      const h = appendVertex(g, m);
      if (canColour(h, parentChi) || !everyEdgeCritical(h, k)) continue;
      if (insertDistinct(unique, h)) rows.push({k, graph:h});
    }
  }
  return rows;
}

function main() {
  const limit = Number(process.argv[2] || '10');
  if (limit < 5 || limit > 10) throw new Error('Supported maximum order is 5 through 10.');
  let graphs = [[]];
  const countsByOrder = [1], critical = [];
  for (let n = 1; n <= limit; n++) {
    if (n >= 5) critical.push(...criticalChildren(graphs, n));
    if (n < limit) {
      graphs = allChildren(graphs);
      countsByOrder.push(graphs.length);
    }
  }
  const result = JSON.stringify({unlabelledParentCounts:countsByOrder, critical});
  if (process.argv[3]) fs.writeFileSync(process.argv[3], result + '\n', 'utf8');
  else console.log(result);
}

module.exports = {canColour, isomorphic, vertexTypes};
if (require.main === module) main();
