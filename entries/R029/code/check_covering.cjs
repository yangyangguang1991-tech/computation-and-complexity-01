'use strict';

// Nodes are qubits, and each column records one qubit's axis in every setting.
const fs = require('node:fs');
const path = require('node:path');

function decodeGraph6(line) {
  const order = line.charCodeAt(0) - 63;
  if (order < 1 || order > 20 || line.length !== 1 + Math.ceil(order * (order - 1) / 12)) {
    throw new Error('Unexpected small graph6 record: ' + line);
  }
  const graph = Array(order).fill(0);
  let index = 0;
  for (let v = 1; v < order; v++) {
    for (let u = 0; u < v; u++, index++) {
      const digit = line.charCodeAt(1 + Math.floor(index / 6)) - 63;
      if ((digit >> (5 - index % 6)) & 1) {
        graph[v] |= 1 << u;
        graph[u] |= 1 << v;
      }
    }
  }
  return graph;
}

function bitCount(value) {
  let n = 0;
  for (; value; value &= value - 1) n++;
  return n;
}

function normalize(symbols) {
  const labels = new Map();
  return Array.from(symbols, x => {
    if (!labels.has(x)) labels.set(x, labels.size);
    return labels.get(x);
  }).join('');
}

function extraCellTypes(rows) {
  const permutations = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
  const types = new Map();
  function visit(chosen, start) {
    if (chosen.length === rows - 9) {
      let key = null;
      for (const p of permutations) for (const q of permutations) {
        const sorted = chosen.map(c => 3 * p[Math.floor(c / 3)] + q[c % 3]).sort().join('');
        if (key === null || sorted < key) key = sorted;
      }
      if (!types.has(key)) types.set(key, chosen);
      return;
    }
    for (let c = start; c < 9; c++) visit([...chosen, c], c);
  }
  visit([], 0);
  return [...types.values()];
}

function columnSpace(rows) {
  if (rows < 9 || rows > 13) throw new Error('Supported lengths are 9 through 13.');
  const words = [];
  const counts = [0, 0, 0];
  function extend(word, largest) {
    if (Math.min(...counts) + rows - word.length < 3) return;
    if (word.length === rows) { words.push(word); return; }
    for (let axis = 0; axis <= Math.min(2, largest + 1); axis++) {
      counts[axis]++;
      extend(word + axis, Math.max(largest, axis));
      counts[axis]--;
    }
  }
  extend('', -1);
  const ids = new Map(words.map((w, i) => [w, i]));
  const masks = words.map(w => {
    const m = [0, 0, 0];
    for (let i = 0; i < w.length; i++) m[w[i]] |= 1 << i;
    return m;
  });
  function compatible(i, j) {
    const a = masks[i], b = masks[j];
    return (a[0]&b[0]) && (a[0]&b[1]) && (a[0]&b[2]) &&
           (a[1]&b[0]) && (a[1]&b[1]) && (a[1]&b[2]) &&
           (a[2]&b[0]) && (a[2]&b[1]) && (a[2]&b[2]);
  }
  const anchors = extraCellTypes(rows).map(extras => {
    const cells = [0, 1, 2, 3, 4, 5, 6, 7, 8, ...extras];
    const a = ids.get(normalize(cells.map(c => Math.floor(c / 3))));
    const b = ids.get(normalize(cells.map(c => c % 3)));
    const domains = [[], [], [], []];
    for (let i = 0; i < words.length; i++) {
      domains[0].push(i);
      const left = compatible(i, a), right = compatible(i, b);
      if (left) domains[1].push(i);
      if (right) domains[2].push(i);
      if (left && right) domains[3].push(i);
    }
    return { a, b, domains };
  });
  return { words, compatible, anchors };
}

// An anchor pair has one occurrence of each axis pair plus N-9 excess cells.
// Domain restriction deletes only columns incompatible with an assigned neighbour.
function covering(graph, space) {
  const n = graph.length, degree = graph.map(bitCount);
  let left, right, best = -1;
  for (let i = 0; i < n; i++) for (let j = 0; j < i; j++) {
    if (!(graph[i] >> j & 1)) continue;
    const score = 100 * bitCount(graph[i] & graph[j]) + degree[i] + degree[j];
    if (score > best) { left = i; right = j; best = score; }
  }
  if (best === -1) throw new Error('Input must have an edge.');
  const assigned = Array(n).fill(-1);
  let nodes = 0;
  function extend(domains, count) {
    nodes++;
    if (count === n) return assigned.map(i => space.words[i]);
    let v = -1;
    for (let i = 0; i < n; i++) {
      if (assigned[i] >= 0) continue;
      if (v < 0 || domains[i].length < domains[v].length ||
          (domains[i].length === domains[v].length && degree[i] > degree[v])) v = i;
    }
    for (const column of domains[v]) {
      const next = domains.slice();
      let feasible = true;
      assigned[v] = column;
      for (let j = 0; j < n; j++) {
        if (assigned[j] >= 0 || !(graph[v] >> j & 1)) continue;
        next[j] = domains[j].filter(other => space.compatible(column, other));
        if (next[j].length === 0) { feasible = false; break; }
      }
      if (feasible) {
        const result = extend(next, count + 1);
        if (result) return result;
      }
      assigned[v] = -1;
    }
    return null;
  }
  for (const { a, b, domains } of space.anchors) {
    assigned[left] = a;
    assigned[right] = b;
    const start = graph.map(edges => domains[(edges >> left & 1) + 2 * (edges >> right & 1)]);
    const columns = extend(start, 2);
    if (columns) return { nodes, columns };
  }
  return { nodes, columns: null };
}

function runCatalogue() {
  const [filename, rowText, firstText, endText] = process.argv.slice(2);
  if (!filename || !rowText) throw new Error('Usage: node check_covering.cjs GRAPH6_FILE ROWS [FIRST [END]]');
  const rows = Number(rowText);
  const records = fs.readFileSync(filename, 'utf8').trim().split(/\s+/);
  const start = firstText ? Number(firstText) : 0;
  const end = endText ? Math.min(records.length, Number(endText)) : records.length;
  const space = columnSpace(rows);
  let nodes = 0, tested = 0;
  for (let i = start; i < end; i++) {
    const graph = decodeGraph6(records[i]);
    const result = covering(graph, space);
    tested++;
    nodes += result.nodes;
    if (result.columns) {
      console.log(JSON.stringify({file:path.basename(filename), rows, i, record:records[i], graph, nodes, tested, columns:result.columns}));
      return;
    }
  }
  console.log(JSON.stringify({file:path.basename(filename), rows, start, end, nodes, tested, columns:null}));
}

module.exports = {decodeGraph6, bitCount, columnSpace, extraCellTypes, covering};
if (require.main === module) runCatalogue();

