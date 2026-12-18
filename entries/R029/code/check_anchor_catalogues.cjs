'use strict';
const assert = require('node:assert/strict');
const {decodeGraph6, columnSpace, covering} = require('./check_covering.cjs');
const {isomorphic, vertexTypes, canColour} = require('./generate_critical.cjs');
const graphs = require('./anchor_critical.json').critical;
const official = require('./anchor_reference_graphs.json');
const sample = require('./anchor_witness.json');
const ring = require('./anchor_ring.json');

function matchBoth(collection, target) {
  assert.equal(collection.length, target.length);
  const unmatched = target.map(graph => ({graph, types:vertexTypes(graph)}));
  for (const g of collection) {
    const types = vertexTypes(g);
    const key = types.slice().sort().join('/');
    const i = unmatched.findIndex(item => key === item.types.slice().sort().join('/') && isomorphic(g, item.graph, types, item.types));
    assert(i >= 0);
    unmatched.splice(i, 1);
  }
  assert.equal(unmatched.length, 0);
}

const ours = graphs.filter(r => r.graph.length === 10).map(r => r.graph);

const fs = require('node:fs');
const crypto = require('node:crypto');
const path = require('node:path');
const external = process.argv[2];
assert.equal(ours.length, 187);
assert.equal(graphs.length, 215);
assert.deepEqual([7,8,9,10].map(n => graphs.filter(g => g.graph.length === n).length), [1,3,24,187]);

// Check the color threshold, edge criticality, and absence of duplicate
// isomorphism classes without consulting a third-party data set.
const groups = new Map();
for (const {graph,k} of graphs) {
  assert(canColour(graph,k) && !canColour(graph,k-1));
  const types = vertexTypes(graph);
  const key = [k,graph.length,...types.slice().sort()].join('/');
  const group = groups.get(key) || [];
  for (const other of group) assert(!isomorphic(graph,other.graph,types,other.types));
  group.push({graph,types});
  groups.set(key,group);
  for (let i=0;i<graph.length;++i) for (let j=0;j<i;++j) {
    if (!(graph[i] >> j & 1)) continue;
    const h=graph.slice();
    h[i]^=1<<j;
    h[j]^=1<<i;
    assert(canColour(h,k-1));
  }
}

// Read the external files as data only. No code from them is executed.
function compareCatalogues(folder) {
  const contents = new Map();
  for (const [file,expected] of Object.entries(official.original_sha256)) {
    const buf = fs.readFileSync(path.join(folder,file));
    assert.equal(crypto.createHash('sha256').update(buf).digest('hex'),expected,file);
    contents.set(file,buf.toString('ascii'));
  }
  const lalonde = [];
  for (const [file,count] of Object.entries(official.graph6_records)) {
    const lines = contents.get(file).trimEnd().split(/\r?\n/);
    assert.equal(lines.length,count);
    if (file.startsWith('crit_10_')) lalonde.push(...lines.map(decodeGraph6));
    if (file === 'crit_11_5.g6') {
      const witness = require('./graph6-witness.json');
      assert.equal(lines[witness.source_line-1],witness.encoding);
      assert.equal(witness.encoding,official.order_eleven_five_critical);
    }
    if (file === 'crit_11_6.g6') assert(lines.includes(ring.graph6));
  }
  matchBoth(lalonde,ours);
  const royle = Array.from({length:official.royle_count},() => Array(10).fill(0));
  for (const [,s,t] of contents.get('ec10.m').matchAll(/\{\{(\d+),(\d+)\}\}/g)) {
    const u = Number(s)-1, v = Number(t)-1, index = Math.floor(u/10);
    assert.equal(index,Math.floor(v/10));
    const i=u%10, j=v%10;
    assert(i<j && !(royle[index][i] >> j & 1));
    royle[index][i] |= 1 << j;
    royle[index][j] |= 1 << i;
  }
  const eligible = royle.filter(g => !canColour(g,4) && g.some((r,i) => r !== (1023 ^ (1 << i))));
  matchBoth(eligible,ours);
  return {verified_files:contents.size, royle_order_ten:royle.length,
          matched_in_each_catalogue:ours.length, checked_witnesses:2};
}
const comparison = external ? compareCatalogues(external) : null;

const contexts = new Map();
const thresholds = {5:10,6:11,7:11,8:12};
let totalNodes = 0;
for (const {graph,k} of graphs) {
  const n = thresholds[k];
  if (!contexts.has(n)) contexts.set(n,columnSpace(n));
  const result = covering(graph, contexts.get(n));
  assert.equal(result.columns, null);
  totalNodes += result.nodes;
}
const witness = Array(sample.qubits.length).fill(0);
for (const [a,b] of sample.edges) { witness[a] |= 1 << b; witness[b] |= 1 << a; }
const named = decodeGraph6(official.order_eleven_five_critical);
assert(isomorphic(witness,named,vertexTypes(witness),vertexTypes(named)));
function checkPairs(g, columns) {
  for (let i = 0; i < g.length; i++) for (let j = 0; j < i; j++) {
    if (!(g[i] >> j & 1)) continue;
    const pairs = new Set([...columns[i]].map((value,r) => value + columns[j][r]));
    assert.equal(pairs.size, 9);
  }
}
checkPairs(named,official.second_cover_same_graph);
const cycle = Array.from({length:11},(_,i) => {
  let m = 0;
  for (let j = 0; j < 11; j++) {
    const d = Math.min((i-j+11)%11,(j-i+11)%11);
    if (d > 0 && d <= 3) m |= 1 << j;
  }
  return m;
});
checkPairs(cycle,ring.columns);
assert(isomorphic(cycle,decodeGraph6(ring.graph6),vertexTypes(cycle),vertexTypes(decodeGraph6(ring.graph6))));
assert.equal(covering(cycle, contexts.get(10)).columns, null);
assert.equal(totalNodes,4697164);
const result = {graphs_excluded:graphs.length, search_nodes:totalNodes,
  nonisomorphic_critical_graphs_of_order_ten:ours.length,
  five_chromatic_witness_checked:true, cyclic_six_chromatic_witness_checked:true};
if (comparison) result.external_comparison=comparison;
console.log(JSON.stringify(result,null,2));
