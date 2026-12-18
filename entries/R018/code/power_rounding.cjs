'use strict';

/**
 * Exact constructive rounding for the finite-power stable-set theorem.
 * No packages are required. All rational arithmetic uses BigInt.
 *
 * Input:
 *   { graph: {vertices: n, edges: [[u,v], ...]},
 *     point: {numerators: [A_i, ...], denominator: D}, p: positiveInteger,
 *     coloring: {totalMass: F,
 *                sets: [{vertices: independentSet, mass: nonnegativeInteger}, ...]} }
 * Integers may be decimal strings, BigInts, or SAFE integer Numbers. JSON
 * output always represents arithmetic integers as strings. Vertex indices
 * and the vertex count are safe integer Numbers. Vertices are 0,...,n-1.
 *
 * Preconditions: 0<=A_i<=D; A_i+A_j<=D on every edge; D,F>0; color
 * masses sum to F; every vertex has color coverage >= F/2^p. Color weights
 * may have any common integer scaling. The coloring need not be optimal.
 *
 * Construction: let U=2T be uniform on (0,1). Partition U at
 * 2 min(A_i,D-A_i)/D. In an interval [L/D,R/D], use its midpoint
 * T=(L+R)/(4D), I={4A_i>4D-(L+R)},
 * H={L+R<=4A_i<=4D-(L+R)}. For each color C return I union (C intersect H)
 * with numerator (R-L)*mass(C) and common denominator D*F. Identical
 * supports are combined; no reduction of this prescribed denominator occurs.
 *
 * Proof: v=1_I+(1/2)1_H is half-integral and E[v_i]=A_i/D. Edge feasibility
 * makes I stable with no edges from I to H. Conditional color marginals
 * dominate v_i^p. Jensen (p>=1) then gives E[selection_i]>=(A_i/D)^p.
 * Endpoints have measure zero; midpoint computations are exact integers.
 *
 * Independent verification:
 *   checkDistribution(graph, target, distribution)
 * takes ONLY a graph, rational target marginals, and the proposed distribution.
 * It does not use the point, exponent, coloring, intervals, or proof metadata.
 * It checks nonnegative masses, normalization, each support's independence,
 * and every marginal inequality by integer cross multiplication.
 *
 * CLI (paths are relative to the caller; bundled example uses __dirname):
 *   node power_rounding.cjs selftest
 *   node power_rounding.cjs construct input.json
 *   node power_rounding.cjs check certificate.json
 *   node power_rounding.cjs example
 * construct accepts either a raw input or {input: ...}; check accepts a
 * JSON object with graph, target, distribution (extra fields are ignored).
 * Commands print JSON to stdout and never write files themselves.
 */

const fs = require('node:fs');
const path = require('node:path');

function ensure(condition, message) {
  if (!condition) throw new Error(message);
}

function integer(value, label) {
  if (typeof value === 'bigint') return value;
  if (typeof value === 'number') {
    ensure(Number.isSafeInteger(value), `${label} must be a safe integer or a decimal string`);
    return BigInt(value);
  }
  ensure(typeof value === 'string' && /^-?\d+$/.test(value), `${label} must be an integer`);
  return BigInt(value);
}

function graphData(graph) {
  ensure(graph && Number.isSafeInteger(graph.vertices) && graph.vertices >= 0,
    'graph.vertices must be a nonnegative safe integer');
  ensure(Array.isArray(graph.edges), 'graph.edges must be an array');
  const n = graph.vertices;
  const neighbors = Array.from({ length: n }, () => new Set());
  const edges = [];
  for (const edge of graph.edges) {
    ensure(Array.isArray(edge) && edge.length === 2, 'every edge must have two endpoints');
    const [a, b] = edge;
    ensure(Number.isSafeInteger(a) && Number.isSafeInteger(b) &&
      a >= 0 && b >= 0 && a < n && b < n && a !== b, 'invalid edge endpoint or self-loop');
    if (!neighbors[a].has(b)) {
      neighbors[a].add(b);
      neighbors[b].add(a);
      edges.push(a < b ? [a, b] : [b, a]);
    }
  }
  edges.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
  return { n, edges, neighbors };
}

function stableSet(vertices, graph, label) {
  ensure(Array.isArray(vertices), `${label} vertices must be an array`);
  const selected = new Set();
  for (const v of vertices) {
    ensure(Number.isSafeInteger(v) && v >= 0 && v < graph.n, `${label} has an invalid vertex`);
    ensure(!selected.has(v), `${label} repeats a vertex`);
    for (const u of selected) ensure(!graph.neighbors[v].has(u), `${label} is not independent`);
    selected.add(v);
  }
  return [...selected].sort((a, b) => a - b);
}

function rationalVector(vector, n, label) {
  ensure(vector && Array.isArray(vector.numerators) && vector.numerators.length === n,
    `${label} needs exactly ${n} numerators`);
  const denominator = integer(vector.denominator, `${label}.denominator`);
  ensure(denominator > 0n, `${label}.denominator must be positive`);
  const numerators = vector.numerators.map((value, i) => {
    const a = integer(value, `${label}.numerators[${i}]`);
    ensure(a >= 0n && a <= denominator, `${label} coordinate is outside [0,1]`);
    return a;
  });
  return { numerators, denominator };
}

function compareSupports(a, b) {
  for (let i = 0; i < Math.min(a.length, b.length); i++) {
    if (a[i] !== b[i]) return a[i] - b[i];
  }
  return a.length - b.length;
}

function construct(input) {
  ensure(input && typeof input === 'object', 'input must be an object');
  const graph = graphData(input.graph);
  const { numerators: A, denominator: D } = rationalVector(input.point, graph.n, 'point');
  for (const [u, v] of graph.edges) ensure(A[u] + A[v] <= D, 'point violates an edge inequality');
  const p = integer(input.p, 'p');
  ensure(p >= 1n, 'p must be a positive integer');
  ensure(input.coloring && Array.isArray(input.coloring.sets), 'coloring.sets must be an array');
  const F = integer(input.coloring.totalMass, 'coloring.totalMass');
  ensure(F > 0n, 'coloring.totalMass must be positive');
  const coverage = Array(graph.n).fill(0n);
  let total = 0n;
  const colors = input.coloring.sets.map((term, i) => {
    ensure(term && typeof term === 'object', `color ${i} must be an object`);
    const vertices = stableSet(term.vertices, graph, `color ${i}`);
    const mass = integer(term.mass, `color ${i} mass`);
    ensure(mass >= 0n, 'color mass must be nonnegative');
    total += mass;
    for (const v of vertices) coverage[v] += mass;
    return { vertices, mass };
  });
  ensure(total === F, 'color masses do not sum to coloring.totalMass');
  const scale = 2n ** p;
  for (let i = 0; i < graph.n; i++) {
    ensure(coverage[i] * scale >= F, `coloring coverage is too small at vertex ${i}`);
  }

  const cuts = new Set(['0', D.toString()]);
  for (const a of A) cuts.add((2n * (a < D - a ? a : D - a)).toString());
  const endpoints = [...cuts].map(BigInt).sort((a, b) => a < b ? -1 : a > b ? 1 : 0);
  const aggregated = new Map();
  const intervals = [];
  for (let j = 0; j + 1 < endpoints.length; j++) {
    const L = endpoints[j], R = endpoints[j + 1], midpointSum = L + R;
    const I = [], H = [];
    for (let i = 0; i < graph.n; i++) {
      if (4n * A[i] > 4n * D - midpointSum) I.push(i);
      else if (midpointSum <= 4n * A[i] && 4n * A[i] <= 4n * D - midpointSum) H.push(i);
    }
    const halfVertices = new Set(H);
    intervals.push({ leftNumerator: L.toString(), rightNumerator: R.toString(),
      unitVertices: I, halfVertices: H });
    for (const color of colors) {
      if (color.mass === 0n) continue;
      const vertices = [...I, ...color.vertices.filter(v => halfVertices.has(v))].sort((a, b) => a - b);
      const key = vertices.join(',');
      const mass = (R - L) * color.mass;
      const prior = aggregated.get(key);
      if (prior) prior.mass += mass;
      else aggregated.set(key, { vertices, mass });
    }
  }
  const terms = [...aggregated.values()].sort((a, b) => compareSupports(a.vertices, b.vertices))
    .map(term => ({ vertices: term.vertices, mass: term.mass.toString() }));
  return {
    graph: { vertices: graph.n, edges: graph.edges },
    target: { numerators: A.map(a => (a ** p).toString()), denominator: (D ** p).toString() },
    distribution: { denominator: (D * F).toString(), terms },
    construction: {
      method: 'Exact threshold decomposition followed by a supplied independent-set coloring',
      p: p.toString(), intervalDenominator: D.toString(), coloringTotalMass: F.toString(),
      coloringCoverageNumerators: coverage.map(String), intervals,
      claim: 'Every distribution marginal is at least the corresponding target (A_i/D)^p.'
    }
  };
}

/** Independent result checker. No rounding/coloring input or construction trace is accepted. */
function checkDistribution(graphInput, targetInput, distribution) {
  const graph = graphData(graphInput);
  const target = rationalVector(targetInput, graph.n, 'target');
  ensure(distribution && Array.isArray(distribution.terms), 'distribution.terms must be an array');
  const denominator = integer(distribution.denominator, 'distribution.denominator');
  ensure(denominator > 0n, 'distribution.denominator must be positive');
  const marginals = Array(graph.n).fill(0n);
  let total = 0n;
  for (let j = 0; j < distribution.terms.length; j++) {
    const term = distribution.terms[j];
    ensure(term && typeof term === 'object', `distribution term ${j} must be an object`);
    const vertices = stableSet(term.vertices, graph, `distribution term ${j}`);
    const mass = integer(term.mass, `distribution term ${j} mass`);
    ensure(mass >= 0n, 'distribution mass must be nonnegative');
    total += mass;
    for (const v of vertices) marginals[v] += mass;
  }
  ensure(total === denominator, 'distribution is not normalized');
  const slack = marginals.map((mass, i) => {
    const difference = mass * target.denominator - target.numerators[i] * denominator;
    ensure(difference >= 0n, `distribution marginal is below target at vertex ${i}`);
    return difference;
  });
  return {
    status: 'PASS', termsChecked: distribution.terms.length,
    totalMass: total.toString(), marginalDenominator: denominator.toString(),
    marginalNumerators: marginals.map(String),
    slackDenominator: (denominator * target.denominator).toString(),
    slackNumerators: slack.map(String)
  };
}

// This is a sample-provenance check, separate from the general distribution checker.
function verifyQuantumExample(certificate, input) {
  const graph = graphData(input.graph);
  ensure(Array.isArray(certificate.paulis) && certificate.paulis.length === graph.n,
    'quantum example needs one Pauli word per vertex');
  const words = certificate.paulis;
  const qubits = words.length ? words[0].length : 0;
  ensure(qubits <= 20 && words.every(w => typeof w === 'string' &&
    w.length === qubits && /^[IXYZ]*$/.test(w)), 'invalid sample Pauli words');
  ensure(Array.isArray(certificate.integerState) &&
    certificate.integerState.length === 2 ** qubits, 'sample state dimension mismatch');
  const psi = certificate.integerState.map((z, i) => {
    ensure(Array.isArray(z) && z.length === 2, 'sample state entry must be [real,imaginary]');
    return z.map((a, j) => integer(a, `state[${i}][${j}]`));
  });
  const norm = psi.reduce((s, [r, i]) => s + r * r + i * i, 0n);
  ensure(norm > 0n, 'sample state must be nonzero');
  const means = words.map(word => {
    let re = 0n, im = 0n;
    for (let j = 0; j < psi.length; j++) {
      let destination = j, phase = 0;
      for (let bit = 0; bit < qubits; bit++) {
        const occupied = (j >> bit) & 1;
        if (word[bit] === 'X') destination ^= 1 << bit;
        if (word[bit] === 'Z') phase += occupied ? 2 : 0;
        if (word[bit] === 'Y') { destination ^= 1 << bit; phase += occupied ? 3 : 1; }
      }
      let [r, i] = psi[j];
      switch (phase % 4) {
        case 1: [r, i] = [-i, r]; break;
        case 2: [r, i] = [-r, -i]; break;
        case 3: [r, i] = [i, -r]; break;
      }
      const [a, b] = psi[destination];
      re += a * r + b * i;
      im += a * i - b * r;
    }
    ensure(im === 0n, 'sample has a non-real Pauli expectation');
    return re;
  });
  for (let u = 0; u < graph.n; u++) for (let v = u + 1; v < graph.n; v++) {
    let parity = 0;
    for (let b = 0; b < qubits; b++) {
      if (words[u][b] !== 'I' && words[v][b] !== 'I' && words[u][b] !== words[v][b]) parity ^= 1;
    }
    ensure(Boolean(parity) === graph.neighbors[u].has(v), 'sample Pauli graph mismatch');
  }
  const point = rationalVector(input.point, graph.n, 'sample point');
  means.forEach((mu, i) => ensure(point.numerators[i] * norm * norm ===
    mu * mu * point.denominator, 'sample squared means do not match the input point'));
  return { status: 'PASS', stateNormSquared: norm.toString(),
    expectationNumerators: means.map(String), expectationDenominator: norm.toString(),
    squaredExpectationSumNumerator: means.reduce((s, mu) => s + mu * mu, 0n).toString(),
    squaredExpectationSumDenominator: (norm * norm).toString() };
}

function makeExample() {
  const edges = [];
  for (let u = 0; u < 7; u++) for (let v = u + 1; v < 7; v++) {
    if (v - u !== 1 && v - u !== 6) edges.push([u, v]);
  }
  const means = [5538n, -5524n, 5457n, 5457n, 5524n, 5538n, -5524n];
  const input = {
    graph: { vertices: 7, edges },
    point: { numerators: means.map(mu => (mu * mu).toString()), denominator: (10073n ** 2n).toString() },
    p: 2,
    coloring: { totalMass: '7', sets: Array.from({ length: 7 }, (_, i) =>
      ({ vertices: [i, (i + 1) % 7], mass: '1' })) }
  };
  const quantumCertificate = {
    source: 'Exact anti-C7 state also supplied in graph_entropy_certificate.json; this file is self-contained.',
    convention: 'First Pauli letter is the least significant qubit. Normalize the integer state by its Euclidean norm.',
    paulis: ['XII', 'IXI', 'ZII', 'ZZI', 'YYX', 'YZZ', 'XZY'],
    integerState: [['41', '41'], ['0', '24'], ['-17', '-17'], ['-24', '0'],
      ['57', '0'], ['17', '-17'], ['-24', '0'], ['-17', '-17']]
  };
  const result = construct(input);
  return {
    format: 'power-rounding-example-v1',
    description: 'Complement of C7; x_i=(Pauli expectation)^2; p=2; each cycle edge is one color of mass 1. The returned marginals dominate the fourth powers of the Pauli expectations.',
    input, quantumCertificate, ...result,
    verification: checkDistribution(result.graph, result.target, result.distribution),
    quantumVerification: verifyQuantumExample(quantumCertificate, input),
    usage: [
      'node power_rounding.cjs selftest',
      'node power_rounding.cjs check power_rounding_example.json',
      'node power_rounding.cjs construct power_rounding_example.json',
      "const {construct,checkDistribution}=require('./power_rounding.cjs'); const r=construct(input); checkDistribution(r.graph,r.target,r.distribution);"
    ],
    limits: [
      'This constructs a dominating independent-set distribution, not necessarily the distribution with smallest support or exact target marginals.',
      'The p=2 example is an integer-power construction and by itself is not a proof of the stronger k=3 anti-odd-cycle result.',
      'All arithmetic integers in JSON are strings; vertex indices and p may be safe integer Numbers.'
    ]
  };
}

function selfTest(exampleFile = path.join(__dirname, 'power_rounding_example.json')) {
  const example = JSON.parse(fs.readFileSync(exampleFile, 'utf8').replace(/^\uFEFF/, ''));
  const result = construct(example.input);
  ensure(JSON.stringify(result.graph) === JSON.stringify(example.graph), 'example graph differs from reconstruction');
  ensure(JSON.stringify(result.target) === JSON.stringify(example.target), 'example target differs from reconstruction');
  ensure(JSON.stringify(result.distribution) === JSON.stringify(example.distribution), 'example distribution differs from reconstruction');
  const checked = checkDistribution(example.graph, example.target, example.distribution);
  const quantum = verifyQuantumExample(example.quantumCertificate, example.input);
  const clone = value => JSON.parse(JSON.stringify(value));
  const negative = [];
  function rejects(name, action) {
    let failure;
    try { action(); } catch (error) { failure = error; }
    ensure(failure, `negative test was incorrectly accepted: ${name}`);
    negative.push({ name, rejected: true, reason: failure.message });
  }
  function badInput(name, mutate) {
    rejects(name, () => { const x = clone(example.input); mutate(x); construct(x); });
  }
  badInput('zero exponent', x => { x.p = 0; });
  badInput('noninteger exponent', x => { x.p = 1.5; });
  badInput('zero denominator', x => { x.point.denominator = '0'; });
  badInput('unsafe numeric integer', x => { x.point.denominator = Number.MAX_SAFE_INTEGER + 1; });
  badInput('coordinate outside unit interval', x => { x.point.numerators[0] = '-1'; });
  badInput('violated graph edge', x => {
    const [u, v] = x.graph.edges[0]; x.point.numerators[u] = x.point.denominator; x.point.numerators[v] = x.point.denominator;
  });
  badInput('color is not independent', x => { x.coloring.sets[0].vertices = x.graph.edges[0]; });
  badInput('color repeats a vertex', x => { x.coloring.sets[0].vertices = [0, 0]; });
  badInput('negative color mass', x => { x.coloring.sets[0].mass = '-1'; });
  badInput('wrong coloring total', x => { x.coloring.totalMass = '8'; });
  badInput('insufficient coloring coverage', x => { x.coloring = { totalMass: '1', sets: [{ vertices: [], mass: '1' }] }; });
  rejects('checker: wrong normalization', () => {
    const d = clone(result.distribution); d.terms[0].mass = (BigInt(d.terms[0].mass) + 1n).toString();
    checkDistribution(result.graph, result.target, d);
  });
  rejects('checker: non-independent support', () => {
    const d = clone(result.distribution); d.terms[0].vertices = result.graph.edges[0];
    checkDistribution(result.graph, result.target, d);
  });
  rejects('checker: negative mass', () => {
    const d = clone(result.distribution); d.terms[0].mass = '-1';
    checkDistribution(result.graph, result.target, d);
  });
  rejects('checker: normalized but below target', () => {
    checkDistribution(result.graph, result.target,
      { denominator: '1', terms: [{ vertices: [], mass: '1' }] });
  });
  rejects('checker: duplicate vertex', () => {
    const d = clone(result.distribution); d.terms[0].vertices = [0, 0];
    checkDistribution(result.graph, result.target, d);
  });
  rejects('checker: invalid target', () => {
    const t = clone(result.target); t.numerators[0] = (BigInt(t.denominator) + 1n).toString();
    checkDistribution(result.graph, t, result.distribution);
  });

  let positiveCases = 1;
  function checkInput(input) {
    const r = construct(input);
    checkDistribution(r.graph, r.target, r.distribution);
    positiveCases++;
  }
  checkInput({ graph: { vertices: 0, edges: [] }, point: { numerators: [], denominator: '1' },
    p: 1, coloring: { totalMass: '1', sets: [{ vertices: [], mass: '1' }] } });
  checkInput({ graph: { vertices: 2, edges: [[0, 1]] }, point: { numerators: ['3', '0'], denominator: '3' },
    p: 1, coloring: { totalMass: '2', sets: [{ vertices: [0], mass: '1' }, { vertices: [1], mass: '1' }] } });
  checkInput({ graph: { vertices: 2, edges: [[0, 1]] }, point: { numerators: ['1', '1'], denominator: '2' },
    p: 1, coloring: { totalMass: '2', sets: [{ vertices: [0], mass: '1' }, { vertices: [1], mass: '1' }] } });
  // Deterministic small graph sweep. Coordinates above 1/2 exercise unit vertices.
  let seed = 70819;
  const random = () => { seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0; return seed; };
  for (let test = 0; test < 100; test++) {
    const n = 1 + test % 8, D = 3n + BigInt(test % 19), edges = [];
    for (let u = 0; u < n; u++) for (let v = u + 1; v < n; v++) {
      if (random() % 3 === 0) edges.push([u, v]);
    }
    const A = Array.from({ length: n }, () => BigInt(random()) % (D + 1n));
    for (const [u, v] of edges) if (A[u] + A[v] > D) A[u] = D - A[v];
    let p = 1;
    while (2n ** BigInt(p) < BigInt(n)) p++;
    checkInput({ graph: { vertices: n, edges }, point: { numerators: A, denominator: D }, p,
      coloring: { totalMass: BigInt(n), sets: Array.from({ length: n }, (_, i) => ({ vertices: [i], mass: 1n })) } });
  }
  return {
    status: 'PASS', positiveCases, negativeChecks: negative.length,
    sample: { terms: checked.termsChecked, denominator: checked.marginalDenominator,
      marginalNumerators: checked.marginalNumerators, targetDenominator: result.target.denominator },
    quantum, negativeTests: negative,
    checkerInputs: 'Only graph, target, distribution; construction metadata is neither required nor trusted.',
    commands: ['node power_rounding.cjs construct input.json', 'node power_rounding.cjs check certificate.json']
  };
}

module.exports = { construct, checkDistribution, makeExample, selfTest };

if (require.main === module) {
  try {
    const command = process.argv[2] || 'selftest';
    const filename = process.argv[3];
    let output;
    if (command === 'selftest') output = selfTest(filename ? path.resolve(filename) : undefined);
    else if (command === 'example') output = makeExample();
    else {
      ensure(filename, `${command} requires a JSON filename`);
      const data = JSON.parse(fs.readFileSync(path.resolve(filename), 'utf8').replace(/^\uFEFF/, ''));
      if (command === 'construct') output = construct(data.input || data);
      else if (command === 'check') output = checkDistribution(data.graph, data.target, data.distribution);
      else throw new Error(`unknown command: ${command}`);
    }
    process.stdout.write(JSON.stringify(output, null, 2) + '\n');
  } catch (error) {
    process.stderr.write(`power_rounding: ${error.message}\n`);
    process.exitCode = 1;
  }
}
