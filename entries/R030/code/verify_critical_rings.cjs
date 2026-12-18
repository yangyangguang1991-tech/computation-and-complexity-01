"use strict";
const fs = require("node:fs");
const path = require("node:path");
const crypto = require("node:crypto");

function published(k, md5) {
  const data = fs.readFileSync(path.join(__dirname, "critical_ca_13_2_" + k + "_3.txt"));
  if (crypto.createHash("md5").update(data).digest("hex") !== md5) throw Error("Catalogue checksum");
  return data.toString("utf8").trim().split(/\r?\n/).map(line => {
    const rows = line.trim().split(/\s+/);
    if (rows.length !== 13 || rows.some(w => w.length !== k)) throw Error("Catalogue shape");
    return Array.from({length:k}, (_, j) => {
      const blocks = [0,0,0];
      rows.forEach((row, i) => {blocks[Number(row[j])] |= 1 << i;});
      return blocks;
    });
  });
}

function columns() {
  const list = [], blocks = [0,0,0], size = [0,0,0];
  function extend(i, largest) {
    if (i === 13) {
      if (Math.min(...size) >= 3) list.push(blocks.slice());
      return;
    }
    for (let symbol = 0; symbol <= Math.min(2,largest+1); symbol++) {
      blocks[symbol] |= 1 << i;
      size[symbol]++;
      extend(i+1, Math.max(largest,symbol));
      size[symbol]--;
      blocks[symbol] ^= 1 << i;
    }
  }
  extend(0,-1);
  return list;
}
function compatible(a,b) {
  return a.every(x => (x&b[0]) && (x&b[1]) && (x&b[2]));
}

function extensionCensus(arrays, all, pop) {
  return arrays.map(a => {
    if (a.some((x,i) => a.slice(i+1).some(y => !compatible(x,y)))) throw Error("Invalid base");
    const full = (1 << a.length)-1, signature = new Uint32Array(full+1);
    for (const x of all) {
      let mask = 0;
      a.forEach((y,i) => {if (compatible(x,y)) mask |= 1 << i;});
      signature[mask]++;
    }
    const seven = [];
    for (let s = 0; s <= full; s++) if (pop[s] === 7) {
      let count = 0;
      for (let m = 0; m <= full; m++) if ((m&s) === s) count += signature[m];
      seven.push(count);
    }
    if (seven.some(degree => degree !== 2)) throw Error("Seven-column bound");
    return {full_completions:signature[full], seven_subsets:seven.length, each_seven_completions:2};
  });
}

function repeatObstruction(n) {
  const all = (1<<n)-1, pop = new Uint8Array(all+1);
  for (let x = 1; x <= all; x++) pop[x] = pop[x >> 1] + (x&1);
  const adjacency = [], windows = [];
  for (let i = 0; i < n; i++) {
    let near = 0, window = 1 << i;
    for (let d = 1; d <= 6; d++) {
      near |= (1<<((i+d)%n)) | (1<<((i+n-d)%n));
      window |= 1<<((i+d)%n);
    }
    adjacency.push(near); windows.push(window);
  }
  function forcesTen(singles, r) {
    for (const window of windows) {
      let marked = singles & window;
      if (pop[marked] + r < 8) continue;
      let before;
      do {
        if (pop[marked] + r > 9) return true;
        before = marked;
        let remaining = singles & ~marked;
        while (remaining) {
          const bit = remaining & -remaining;
          remaining ^= bit;
          const v = 31-Math.clz32(bit);
          if (pop[adjacency[v] & marked] + r >= 7) marked |= bit;
        }
      } while (marked !== before);
    }
    return false;
  }
  const tested = Array(8).fill(0), surviving = Array(8).fill(0);
  for (let doubledSites = 1; doubledSites <= all; doubledSites++) {
    const count = pop[doubledSites];
    if (count%2 || count>14) continue;
    const r = count/2;
    tested[r]++;
    if (!forcesTen(all ^ doubledSites,r)) surviving[r]++;
  }
  if (surviving.some(x => x !== 0)) throw Error("Some repeated-site shapes survived");
  return {n, tested_by_r:tested.slice(1), survivors:surviving.slice(1)};
}

const a8 = published(8,"ef6227094239ae287e8c35a35255b3c4");
const a9 = published(9,"39c9a4bfdcabe58f7ad287b05876fb09");
const all = columns(), pop = new Uint8Array(512);
for (let i = 1; i < pop.length; i++) pop[i] = pop[i>>1] + (i&1);
const eight = extensionCensus(a8,all,pop), nine = extensionCensus(a9,all,pop);
if (eight.some(r => r.full_completions !== 1) || nine.some(r => r.full_completions !== 0)) throw Error("Catalogue extension multiplicity");
console.log(JSON.stringify({columns:all.length,eight,nine,cycles:[19,20].map(repeatObstruction)},null,2));
