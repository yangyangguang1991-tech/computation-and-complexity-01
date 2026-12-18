"use strict";

const {SYMBOL_PERMUTATIONS, contingency, pairStabilizer, poolGraph} = require("./balance_partitions.cjs");
const pairKey = (a, b) => a + "," + b;
function inverse(p) {
  const q = [];
  for (let i = 0; i < p.length; i++) q[p[i]] = i;
  return q;
}
function compose(a, b) { return b.map(i => a[i]); }

function orderedStarts(q) {
  const starts = [], groups = [], anchorId = [];
  for (const [anchor, [a, b]] of q.anchors.entries()) {
    const {pool, adj, ids} = poolGraph(q, [a, b]);
    const positions = new Map(pool.map((v, i) => [v, i]));
    const group = pairStabilizer(q.words[a], q.words[b]);
    groups.push(group);
    const actions = group.map(p => pool.map(v => positions.get(q.transform(v, p))));
    if (actions.some(row => row.includes(undefined))) throw Error("Invalid stabilizer action");
    function extend(chosen, candidates, stabilizer) {
      if (chosen.length === 3) {
        if (candidates.length) {
          starts.push([a, b, ...chosen.map(i => pool[i])]);
          anchorId.push(anchor);
        }
        return;
      }
      const seen = new Set();
      for (const i of candidates) {
        if (seen.has(i)) continue;
        for (const action of stabilizer) seen.add(action[i]);
        extend([...chosen, i], candidates.filter(j => adj[i].has(j)), stabilizer.filter(p => p[i] === i));
      }
    }
    extend([], ids, actions);
  }
  return {starts, groups, anchorId};
}

function windowGraph(q) {
  const {starts, groups, anchorId} = orderedStarts(q);
  const census = new Map(), lookup = q.anchors.map(() => new Map());
  for (const [id, [a, b]] of q.anchors.entries()) {
    const cells = contingency(q.words[a], q.words[b]);
    for (const p of SYMBOL_PERMUTATIONS) for (const r of SYMBOL_PERMUTATIONS) {
      const target = [], counts = [];
      for (let j = 0; j < 9; j++) {
        target[j] = 3 * p[Math.floor(j / 3)] + r[j % 3];
        counts[target[j]] = cells[j].length;
      }
      const key = counts.join(",");
      if (!census.has(key)) census.set(key, {id, cells, target});
    }
  }
  const caches = q.anchors.map(() => new Map()), automorphisms = [];
  for (const [number, cols] of starts.entries()) {
    const id = anchorId[number], group = groups[id];
    const triple = cols.slice(2);
    const images = triple.map(v => {
      if (!caches[id].has(v)) caches[id].set(v, group.map(p => q.transform(v, p)));
      return caches[id].get(v);
    });
    const aut = [];
    for (let h = 0; h < group.length; h++) {
      const image = images.map(array => array[h]);
      if (image.every((x, k) => x === triple[k])) aut.push(group[h]);
      const key = image.join(",");
      const previous = lookup[id].get(key);
      if (!previous) lookup[id].set(key, [number, h]);
      else if (previous[0] !== number) throw Error("Two representatives share an orbit");
    }
    automorphisms.push(aut);
  }

  const roots = new Map();
  function rootPair(a, b) {
    const key = pairKey(a, b);
    if (!roots.has(key)) {
      const raw = contingency(q.words[a], q.words[b]);
      const info = census.get(raw.map(cell => cell.length).join(","));
      if (!info) throw Error("Unknown pair type");
      const transport = Array(q.rows);
      for (let j = 0; j < 9; j++) {
        const from = raw[info.target[j]];
        info.cells[j].forEach((position, k) => { transport[position] = from[k]; });
      }
      roots.set(key, {id: info.id, transport, images: new Map()});
    }
    return roots.get(key);
  }
  function canonical(cols) {
    const root = rootPair(cols[0], cols[1]);
    const key = cols.slice(2).map(v => {
      if (!root.images.has(v)) root.images.set(v, q.transform(v, root.transport));
      return root.images.get(v);
    }).join(",");
    const [to, groupElement] = lookup[root.id].get(key);
    // Destination row k is source row pull[k]. Recover the source with its inverse.
    const pull = compose(root.transport, inverse(groups[root.id][groupElement]));
    return {to, pull, push: inverse(pull)};
  }
  const forward = starts.map(cols => q.common(cols).map(v => canonical([...cols.slice(1), v])));
  const reverseOrder = starts.map(cols => canonical(cols.slice().reverse()));
  const backward = reverseOrder.map(first => forward[first.to].map(second => {
    const third = reverseOrder[second.to], pull = compose(compose(first.pull, second.pull), third.pull);
    return {to: third.to, pull, push: inverse(pull)};
  }));

  // Check each recorded transition by transporting literal columns back to the
  // source. The backward check uses the same adjacency definition independently.
  function audit(arcs, backwards) {
    let total = 0;
    for (const [i, edges] of arcs.entries()) {
      const cols = starts[i], actual = [];
      for (const e of edges) {
        const concrete = starts[e.to].map(v => q.transform(v, e.push));
        const overlap = backwards ? concrete.slice(1) : concrete.slice(0, -1);
        const expected = backwards ? cols.slice(0, -1) : cols.slice(1);
        if (overlap.some((v, k) => v !== expected[k])) throw Error("Shift does not preserve overlap");
        actual.push(backwards ? concrete[0] : concrete.at(-1));
      }
      if (actual.sort((a,b) => a-b).join(",") !== q.common(cols).join(",")) throw Error("Missing extension");
      total += edges.length;
    }
    return total;
  }
  const transitions = audit(forward, false);
  if (audit(backward, true) !== transitions) throw Error("Inconsistent orientation counts");
  return {starts, automorphisms, forward, backward, transitions, rows: q.rows};
}

module.exports = {windowGraph, inverse, compose};
