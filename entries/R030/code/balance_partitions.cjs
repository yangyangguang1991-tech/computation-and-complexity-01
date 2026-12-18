"use strict";

// Each column is the partition of measurement rows into its three Pauli axes.
// A restricted-growth word gives the blocks unique labels in order of appearance.
const SYMBOL_PERMUTATIONS = [
  [0, 1, 2], [0, 2, 1], [1, 0, 2],
  [1, 2, 0], [2, 0, 1], [2, 1, 0],
];

function normalize(symbols) {
  const labels = [-1, -1, -1];
  let next = 0, word = "";
  for (const symbol of symbols) {
    if (labels[symbol] < 0) labels[symbol] = next++;
    word += labels[symbol];
  }
  return word;
}

function partitions(rows) {
  const result = [], sizes = [0, 0, 0];
  function extend(prefix, largest) {
    if (prefix.length === rows) {
      if (Math.min(...sizes) >= 3) result.push(prefix);
      return;
    }
    for (let symbol = 0; symbol <= Math.min(2, largest + 1); symbol++) {
      sizes[symbol]++;
      extend(prefix + symbol, Math.max(largest, symbol));
      sizes[symbol]--;
    }
  }
  extend("", -1);
  return result;
}

function pairTypes(rows) {
  // An adjacent pair has a positive 3-by-3 contingency table.
  const types = new Map();
  function place(extra, leastCell) {
    if (extra.length === rows - 9) {
      let key = null;
      for (const p of SYMBOL_PERMUTATIONS) for (const q of SYMBOL_PERMUTATIONS) {
        const image = extra.map(x => 3 * p[Math.floor(x / 3)] + q[x % 3]).sort().join("");
        if (key === null || image < key) key = image;
      }
      if (!types.has(key)) types.set(key, extra);
      return;
    }
    for (let j = leastCell; j < 9; j++) place([...extra, j], j);
  }
  place([], 0);
  return [...types.values()];
}

function makeUniverse(rows) {
  const words = partitions(rows);
  const index = new Map(words.map((word, i) => [word, i]));
  const masks = words.map(word => {
    const blocks = [0, 0, 0];
    for (let r = 0; r < rows; r++) blocks[word[r]] |= 1 << r;
    return blocks;
  });
  function compatible(i, j) {
    const b = masks[j];
    return masks[i].every(a => (a & b[0]) && (a & b[1]) && (a & b[2]));
  }
  const anchors = pairTypes(rows).map(extra => {
    const cells = [0, 1, 2, 3, 4, 5, 6, 7, 8, ...extra];
    return [index.get(normalize(cells.map(x => Math.floor(x / 3)))),
            index.get(normalize(cells.map(x => x % 3)))];
  });
  const width = Math.ceil(words.length / 32);
  const crosses = new Map(), neighborhoods = new Map();
  function crossing(block) {
    if (!crosses.has(block)) {
      const bits = new Uint32Array(width);
      for (let i = 0; i < masks.length; i++) {
        const b = masks[i];
        if ((block & b[0]) && (block & b[1]) && (block & b[2])) bits[i >>> 5] |= 1 << (i & 31);
      }
      crosses.set(block, bits);
    }
    return crosses.get(block);
  }
  function neighbors(i) {
    if (!neighborhoods.has(i)) {
      const [a, b, c] = masks[i].map(crossing);
      const value = new Uint32Array(width);
      for (let k = 0; k < width; k++) value[k] = a[k] & b[k] & c[k];
      neighborhoods.set(i, value);
    }
    return neighborhoods.get(i);
  }
  function common(columns) {
    const lists = columns.map(neighbors), result = [];
    for (let k = 0; k < width; k++) {
      let bits = lists[0][k];
      for (let j = 1; j < lists.length && bits; j++) bits &= lists[j][k];
      while (bits) {
        const first = bits & -bits;
        result.push(32 * k + 31 - Math.clz32(first));
        bits ^= first;
      }
    }
    return result;
  }
  function transform(i, p) {
    return index.get(normalize(p.map(j => words[i][j])));
  }
  return {rows, words, masks, compatible, anchors, common, transform};
}

function contingency(a, b) {
  const cells = Array.from({length: 9}, () => []);
  for (let i = 0; i < a.length; i++) cells[3 * Number(a[i]) + Number(b[i])].push(i);
  return cells;
}

function pairStabilizer(a, b) {
  const cells = contingency(a, b), result = [];
  for (const p of SYMBOL_PERMUTATIONS) for (const q of SYMBOL_PERMUTATIONS) {
    const options = Array.from(a, (value, i) => cells[3 * p[value] + q[b[i]]]);
    if (options.some((v, i) => v.length !== cells[3 * Number(a[i]) + Number(b[i])].length)) continue;
    function bijection(image, used) {
      if (image.length === a.length) {
        result.push(image.slice());
        return;
      }
      for (const j of options[image.length]) if (!(used & (1 << j))) {
        image.push(j);
        bijection(image, used | (1 << j));
        image.pop();
      }
    }
    bijection([], 0);
  }
  return result;
}

function poolGraph(q, pair) {
  const pool = q.common(pair);
  const adj = pool.map(i => new Set(pool.flatMap((j, k) => q.compatible(i, j) ? [k] : [])));
  const ids = pool.map((_, i) => i);
  return {pool, adj, ids};
}

function completionTable(q, cliqueSize) {
  const histogram = {}, smallBlockCases = {};
  for (const pair of q.anchors) {
    const {pool, adj, ids} = poolGraph(q, pair);
    function walk(depth, candidates, least) {
      if (depth === cliqueSize - 1) {
        const degree = candidates.length;
        histogram[degree] = (histogram[degree] || 0) + 1;
        if (cliqueSize === 5 && degree > 0) {
          const small = candidates.map(j => q.masks[pool[j]].filter(block =>
            block.toString(2).replace(/0/g, "").length === 3));
          if (degree !== 2 || small.some(s => s.length !== 1) || small[0][0] !== small[1][0]) {
            throw Error("The common three-row block invariant failed");
          }
          smallBlockCases[degree] = (smallBlockCases[degree] || 0) + 1;
        }
        return;
      }
      for (const i of candidates) if (i >= least) {
        walk(depth + 1, candidates.filter(j => adj[i].has(j)), i + 1);
      }
    }
    walk(2, ids, 0);
  }
  return {hist: histogram, same: smallBlockCases};
}

module.exports = {SYMBOL_PERMUTATIONS, makeUniverse, normalize, contingency, pairStabilizer, poolGraph, completionTable};
