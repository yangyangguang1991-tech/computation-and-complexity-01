'use strict';
// Run: node verify_shadow36.cjs. No external packages are needed.
const fs = require('node:fs');
const path = require('node:path');
const assert = require('node:assert/strict');
const certificate = JSON.parse(fs.readFileSync(path.join(__dirname, 'shadow36_certificate.json'), 'utf8'));
const v = certificate.amplitudes.map(row => row.map(BigInt));
const add = (x, y) => [x[0] + y[0], x[1] + y[1]];
const sub = (x, y) => [x[0] - y[0], x[1] - y[1]];
const mul = ([a,b], [c,d]) => [a*c + 2n*b*d, a*d + b*c];
const neg = x => [-x[0], -x[1]];
const scale = (k, x) => [k*x[0], k*x[1]];
const equal = (x, y) => x[0] === y[0] && x[1] === y[1];
const zero = [0n, 0n];
function pop(x) {
  let n = 0;
  while (x) { x &= x-1; n++; }
  return n;
}
// Accumulate conjugate(v[j xor x]) * i^phase * v[j].
function numerator(p) {
  const x = p & 15, z = p >> 4;
  let re = zero, im = zero;
  for (let j = 0; j < 16; j++) {
    const [a,b,c,d] = v[j ^ x], [e,f,g,h] = v[j];
    const r = add(mul([a,b],[e,f]), mul([c,d],[g,h]));
    const t = sub(mul([a,b],[g,h]), mul([c,d],[e,f]));
    const phase = (pop(x & z) + 2 * pop(j & z)) % 4;
    const [real, imag] = [[r,t],[neg(t),r],[neg(r),neg(t)],[t,neg(r)]][phase];
    re = add(re, real); im = add(im, imag);
  }
  assert.deepEqual(im, zero);
  return re;
}
const norm = numerator(0);
assert.deepEqual(norm, [96n,48n]);
const rootNorm = mul([0n,1n], norm);
const signed = [], profile = {zero:0, oneThird:0, sqrtTwoOverThree:0};
for (let p = 1; p < 256; p++) {
  const value = scale(3n, numerator(p));
  if (equal(value, zero)) profile.zero++;
  else if (equal(value, norm) || equal(value, neg(norm))) profile.oneThird++;
  else {
    assert.ok(equal(value, rootNorm) || equal(value, neg(rootNorm)));
    signed.push(equal(value, rootNorm) ? p : -p);
    profile.sqrtTwoOverThree++;
  }
}
assert.deepEqual(signed, certificate.signed_labels);
assert.deepEqual(profile, {zero:156, oneThird:63, sqrtTwoOverThree:36});
const labels = signed.map(Math.abs);
const anticommutes = (p,q) => (pop((p & 15) & (q >> 4)) + pop((q & 15) & (p >> 4))) % 2;
const counts = Array(labels.length+1).fill(0);
const sizeSeven = [];
// Every commuting set is reached once, by its unique increasing label order.
function enumerate(prefix, candidates) {
  counts[prefix.length]++;
  if (prefix.length === 7) sizeSeven.push(prefix);
  for (let i = 0; i < candidates.length; i++) {
    const chosen = candidates[i];
    const tail = candidates.slice(i+1).filter(q => !anticommutes(chosen,q));
    enumerate([...prefix,chosen],tail);
  }
}
enumerate([], labels);
assert.deepEqual(counts.slice(0,8), [1,36,378,1512,2394,1512,504,72]);
assert.ok(counts.slice(8).every(x => x === 0));
const incidences = labels.map(p => sizeSeven.filter(group => group.includes(p)).length);
assert.ok(incidences.every(n => n === 14));
const degrees = labels.map(p => labels.filter(q => anticommutes(p,q)).length);
assert.ok(degrees.every(n => n === 14));
for (const p of labels) for (const q of labels) if (p < q) {
  const common = labels.filter(r => anticommutes(p,r) && anticommutes(q,r)).length;
  assert.equal(common, anticommutes(p,q) ? 4 : 6);
}
// Strict rational separator 13/6. The second inequality is an exact
// comparison for the previous anti-C7 exponent using a rational upper bound on sqrt(2).
assert.ok(36n**12n * 2n**13n > 7n**12n * 9n**13n);
assert.ok(1415n**2n > 2n*1000n**2n);
assert.ok(7n**6n * 3830n**13n < 2n**6n * 7000n**13n);
const result = {
  status:'PASS', normSquared:'96+48 sqrt(2)', nonidentityProfile:profile,
  independencePolynomial:counts.slice(0,8), exampleCommutingSet:sizeSeven[0],
  maximumCommutingSets:sizeSeven.length, incidencePerVertex:incidences[0],
  stronglyRegularParameters:[36,14,4,6], fractionalChromaticNumber:'36/7',
  singleCopyMomentRatio:'8/7', exponentFormula:'ln(36/7)/ln(3/sqrt(2))',
  exponentApproximation:Math.log(36/7)/Math.log(3/Math.SQRT2), rationalSeparator:'13/6'
};
console.log(JSON.stringify(result,null,2));
