'use strict';
// Exact minimum number of XZ/ZX Bell-pair readouts at a fixed setting count.
// Run on five or six sites. Each readout is charged once per edge per setting.
const assert = require('node:assert/strict');
function catalogue(n, edgeAllowed) {
  const sites = Array.from({length:n}, (_, i) => i);
  const targets = sites.flatMap(i => [[i,'X'], [i,'Z']]);
  for (const i of sites) for (const j of sites.slice(i + 1))
    targets.push([i,'X',j,'X'], [i,'X',j,'Z'], [i,'Z',j,'X']);
  const rows = [];
  const local = Array(n), partner = Array(n).fill(-1);
  function visit(i, cost) {
    if (i === n) {
      let mask = 0n;
      for (const [w, [u, a, v, b]] of targets.entries()) {
        const ordinary = local[u] === a && (v === undefined || local[v] === b);
        const paired = v !== undefined && partner[u] === v && a !== b;
        if (ordinary || paired) mask |= 1n << BigInt(w);
      }
      rows.push({mask, cost});
      return;
    }
    if (partner[i] >= 0) return visit(i + 1, cost);
    for (const axis of ['X', 'Z']) {
      local[i] = axis;
      visit(i + 1, cost);
    }
    local[i] = null;
    for (let j = i + 1; j < n; j++) if (partner[j] < 0 && edgeAllowed(i, j)) {
      partner[i] = j; partner[j] = i; local[j] = null;
      visit(i + 1, cost + 1);
      partner[i] = partner[j] = -1;
    }
  }
  visit(0, 0);
  return {rows, size:targets.length};
}
function weight(mask) {
  let result = 0;
  while (mask) { mask &= mask - 1n; result++; }
  return result;
}
function exactCover(catalogue, maxSettings, maxCost) {
  const {rows, size} = catalogue;
  const all = (1n << BigInt(size)) - 1n;
  const bits = Array.from({length:size}, (_, i) => 1n << BigInt(i));
  const containing = bits.map(bit => rows.filter(row => row.mask & bit));
  const failed = new Set();
  const maxWidth = Math.max(...rows.map(row => weight(row.mask)));
  let nodes = 0;
  function search(todo, slots, budget) {
    nodes++;
    if (!todo) return [];
    if (!slots || weight(todo) > slots * maxWidth) return null;
    const key = todo.toString(16) + '/' + slots + '/' + budget;
    if (failed.has(key)) return null;
    let choices;
    for (const [i, bit] of bits.entries()) if (todo & bit) {
      const available = containing[i].filter(row => row.cost <= budget);
      if (!choices || available.length < choices.length) choices = available;
    }
    if (slots === 1) {
      const last = choices.find(row => (row.mask & todo) === todo);
      return last ? [last] : null;
    }
    const ordered = choices.map(row => ({row, covered:weight(row.mask & todo)}))
      .sort((a,b) => b.covered - a.covered || a.row.cost - b.row.cost);
    for (const {row} of ordered) {
      const rest = search(todo & ~row.mask, slots - 1, budget - row.cost);
      if (rest) return [row, ...rest];
    }
    failed.add(key);
    return null;
  }
  const solution = search(all, maxSettings, maxCost);
  if (solution) {
    assert.equal(solution.reduce((m,r) => m | r.mask, 0n), all);
    assert.ok(solution.length <= maxSettings);
    assert.ok(solution.reduce((s,r) => s + r.cost, 0) <= maxCost);
  }
  return {nodes, possible:solution !== null, costs:solution?.map(r => r.cost)};
}
const graphs = {
  empty: () => false,
  oneEdge: (i,j) => i === 0 && j === 1,
  star: i => i === 0,
  triangle: (i,j) => i < 3 && j < 3,
  matching: (i,j) => i % 2 === 0 && j === i + 1,
  complete: () => true,
  oneIsolated: (i,j) => i > 0 && j > 0,
  twoTriangles: (i,j) => Math.floor(i/3) === Math.floor(j/3)
};
const cases = [
  [5,'empty',0], [5,'complete',1], [5,'complete',2],
  [5,'oneEdge',4], [5,'star',4], [5,'triangle',4], [5,'matching',2],
  [6,'matching',2], [6,'matching',3], [6,'twoTriangles',8], [6,'oneIsolated',8]
];
const checks = cases.map(([n, graph, budget]) => {
  const data = catalogue(n, graphs[graph]);
  return {n,graph,budget,settings:4,candidateRows:data.rows.length,...exactCover(data,4,budget)};
});
assert.deepEqual(checks.map(test => test.possible),
  [false,false,true,false,false,false,true,false,true,false,false]);
console.log(JSON.stringify({status:'PASS',checks},null,2));
