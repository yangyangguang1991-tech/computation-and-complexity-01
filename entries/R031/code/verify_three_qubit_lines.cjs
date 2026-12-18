"use strict";
// A direct three-qubit check using only the six legal weight triples.
// Run with node verify_three_qubit_lines.cjs. No external libraries are used.

function symplecticProduct(x, y) {
  const bits = (x & (y >>> 3)) ^ ((x >>> 3) & y);
  return (bits ^ (bits >>> 1) ^ (bits >>> 2)) & 1;
}

function geometry() {
  const lines = [];
  for (let a = 1; a < 64; a++) {
    for (let b = a + 1; b < 64; b++) {
      if (b < (a ^ b) && symplecticProduct(a, b) === 0) lines.push([a, b, a ^ b]);
    }
  }
  const distinct = new Map();
  for (const line of lines) {
    for (let v = 1; v < 64; v++) {
      if (line.includes(v) || symplecticProduct(v, line[0]) || symplecticProduct(v, line[1])) continue;
      const plane = [...line, v, ...line.map(x => x ^ v)].sort((a, b) => a - b);
      const key = plane.join(",");
      if (!distinct.has(key)) distinct.set(key, plane);
    }
  }
  const planes = [...distinct.values()];
  const contains = planes.map(plane => lines.flatMap((line, i) => line.every(x => plane.includes(x)) ? [i] : []));
  const through = lines.map((_, i) => contains.flatMap((entries, j) => entries.includes(i) ? [j] : []));
  if (planes.length !== 135 || lines.length !== 315 || through.some(t => t.length !== 3)) throw Error("Bad incidence counts");
  return {planes, contains, through};
}

function legalDomains() {
  // Bit 0 permits weight zero, bit 1 permits one, and bit 2 permits two.
  const triples = [];
  for (let a = 0; a <= 2; a++) for (let b = 0; b <= 2 - a; b++) {
    triples.push([1 << a, 1 << b, 1 << (2 - a - b)]);
  }
  return Array.from({length:512}, (_, key) => {
    const domains = [key & 7, (key >>> 3) & 7, (key >>> 6) & 7];
    const supported = [0, 0, 0];
    for (const t of triples) {
      if (domains.every((mask, j) => mask & t[j])) {
        for (let j = 0; j < 3; j++) supported[j] |= t[j];
      }
    }
    return supported;
  });
}

function classify() {
  const {planes, contains, through} = geometry();
  const support = legalDomains(), types = {}, centers = new Map();
  let nodes = 0, answers = 0, simple = 0;

  function propagate(domains, changedLines) {
    const queue = changedLines.slice(), waiting = new Uint8Array(through.length);
    for (const i of queue) waiting[i] = 1;
    for (let head = 0; head < queue.length; head++) {
      const i = queue[head], triple = through[i];
      waiting[i] = 0;
      const key = domains[triple[0]] | (domains[triple[1]] << 3) | (domains[triple[2]] << 6);
      const updated = support[key];
      if (updated[0] === 0) return false;
      for (let j = 0; j < 3; j++) {
        const v = triple[j];
        if (domains[v] === updated[j]) continue;
        domains[v] = updated[j];
        for (const other of contains[v]) if (!waiting[other]) {
          waiting[other] = 1;
          queue.push(other);
        }
      }
    }
    return true;
  }

  function choose(domains) {
    let chosen = -1, bestScore = -1;
    for (let i = 0; i < planes.length; i++) {
      if ([1, 2, 4].includes(domains[i])) continue;
      let score = domains[i] === 7 ? 0 : 20;
      for (const j of contains[i]) for (const v of through[j]) if (domains[v] !== 7) score++;
      if (score > bestScore) { bestScore = score; chosen = i; }
    }
    return chosen;
  }

  function record(domains) {
    const twice = planes.filter((_, i) => domains[i] === 4);
    const once = domains.reduce((n, mask) => n + Number(mask === 2), 0);
    const common = twice.length ? twice[0].filter(p => twice.every(plane => plane.includes(p))) : [];
    const key = [twice.length, once, common.length].join(",");
    for (const triple of through) {
      const total = triple.reduce((n, i) => n + [1, 2, 4].indexOf(domains[i]), 0);
      if (total !== 2) throw Error("Invalid terminal assignment");
    }
    answers++;
    if (!twice.length) simple++;
    types[key] = (types[key] || 0) + 1;
    if (common.length === 1) centers.set(common[0], (centers.get(common[0]) || 0) + 1);
  }

  function search(domains, changes) {
    nodes++;
    if (!propagate(domains, changes)) return;
    const v = choose(domains);
    if (v < 0) { record(domains); return; }
    for (const bit of [1, 2, 4]) if (domains[v] & bit) {
      const child = domains.slice();
      child[v] = bit;
      search(child, contains[v]);
    }
  }

  search(new Uint8Array(planes.length).fill(7), through.map((_, i) => i));
  return {nodes, answers, types, simple, poles: centers.size, counts: [...new Set(centers.values())]};
}

const result = classify();
if (result.answers !== 378 || result.types["5,80,1"] !== 378 || result.simple !== 0 ||
    result.poles !== 63 || result.counts.join(",") !== "6") throw Error("Unexpected classification");
console.log(JSON.stringify(result, null, 2));
