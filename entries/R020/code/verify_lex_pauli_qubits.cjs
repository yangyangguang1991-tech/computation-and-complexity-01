#!/usr/bin/env node
'use strict';
// Exact GF(2) checks for the lexicographic-product rank/flag theorem.
// No dependencies. Run: node verify_lex_pauli_qubits.cjs [output.json]
const fs = require('node:fs');
const path = require('node:path');
const crypto = require('node:crypto');
const assert = require('node:assert/strict');

function rankBits(matrix) {
  const rows = matrix.map(row => row.reduce((a,b,j) => a | (BigInt(b) << BigInt(j)), 0n));
  const basis = new Map();
  for (let v of rows) {
    while (v) {
      const pivot = v.toString(2).length - 1;
      if (basis.has(pivot)) v ^= basis.get(pivot);
      else { basis.set(pivot, v); break; }
    }
  }
  return basis.size;
}
function rankDense(matrix) {
  if (!matrix.length) return 0;
  const a = matrix.map(row => [...row]);
  let r = 0;
  for (let c = 0; c < a[0].length && r < a.length; c++) {
    let p = r;
    while (p < a.length && !a[p][c]) p++;
    if (p === a.length) continue;
    [a[r],a[p]] = [a[p],a[r]];
    for (let i = r + 1; i < a.length; i++) if (a[i][c])
      for (let j = c; j < a[i].length; j++) a[i][j] ^= a[r][j];
    r++;
  }
  return r;
}
function invariant(a, rank = rankBits) {
  const r = rank(a);
  return {n:a.length, rank:r, flag:rank(a.map(row => [...row,1])) - r};
}
function lex(g,h) {
  const n = g.length, m = h.length;
  return Array.from({length:n*m}, (_,u) => Array.from({length:n*m}, (_,v) => {
    const i = Math.floor(u/m), j = u%m, k = Math.floor(v/m), l = v%m;
    return i === k ? h[j][l] : g[i][k];
  }));
}
function graph(n,mask) {
  const a = Array.from({length:n}, () => Array(n).fill(0));
  let k = 0;
  for (let i=0;i<n;i++) for (let j=i+1;j<n;j++) a[i][j]=a[j][i]=(mask>>k++)&1;
  return a;
}
function smallGraphs(maxN) {
  const out=[];
  for (let n=1;n<=maxN;n++) for (let mask=0;mask<2**(n*(n-1)/2);mask++)
    out.push({a:graph(n,mask),n,mask});
  return out;
}
function radicalFlagBrute(a) {
  for (let z=0;z<2**a.length;z++) {
    let odd=0; for(let i=0;i<a.length;i++) odd^=(z>>i)&1;
    if (!odd) continue;
    if (a.every(row => row.reduce((v,b,j)=>v^(b*((z>>j)&1)),0)===0)) return 1;
  }
  return 0;
}
function complementCycle(n) {
  return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>
    i===j || (i+1)%n===j || (j+1)%n===i ? 0 : 1));
}
function pauliBits(word) {
  let x=0n,z=0n;
  for(let i=0;i<word.length;i++) {
    if(word[i]==='X'||word[i]==='Y') x|=1n<<BigInt(i);
    if(word[i]==='Z'||word[i]==='Y') z|=1n<<BigInt(i);
  }
  return {x,z,n:word.length};
}
function parity(v) { let p=0; while(v) {p^=1;v&=v-1n;} return p; }
function anti(p,q) { return parity((p.x&q.z)^(p.z&q.x)); }
function pauliGraph(p) { return p.map(x=>p.map(y=>anti(x,y))); }
function pauliLex(outer,inner) {
  const q=outer[0].n, r=inner[0].n, total=q+outer.length*r;
  return outer.flatMap((p,i)=>inner.map(s=>({
    x:p.x|(s.x<<BigInt(q+i*r)), z:p.z|(s.z<<BigInt(q+i*r)), n:total
  })));
}
// If Q anticommutes with every inner label, outer qubits are unnecessary.
function compressedLex(outerGraph,inner,Q) {
  assert(inner.every(p=>anti(p,Q)===1));
  const g=outerGraph.length,q=Q.n,total=g*q;
  const labels=[];
  for(let i=0;i<g;i++) for(const p of inner) {
    let x=p.x<<BigInt(i*q),z=p.z<<BigInt(i*q);
    for(let k=0;k<i;k++) if(outerGraph[k][i]) {
      x|=Q.x<<BigInt(k*q);z|=Q.z<<BigInt(k*q);
    }
    labels.push({x,z,n:total});
  }
  let x=0n,z=0n;
  for(let i=0;i<g;i++){x|=Q.x<<BigInt(i*q);z|=Q.z<<BigInt(i*q);}
  return {labels,Q:{x,z,n:total}};
}
// Certify the linear map on full label spans, without synthesizing Clifford gates.
function checkSpanIsometry(source,target) {
  assert.equal(source.length,target.length);
  const q=source[0].n,r=target[0].n,basis=new Map();
  for(let i=0;i<source.length;i++) {
    let a=source[i].x|(source[i].z<<BigInt(q));
    let b=target[i].x|(target[i].z<<BigInt(r));
    while(a) {
      const p=a.toString(2).length-1;
      if(basis.has(p)){const v=basis.get(p);a^=v.a;b^=v.b;}
      else {basis.set(p,{a,b});break;}
    }
    if(!a)assert.equal(b,0n,'Pauli label relation was not preserved');
  }
  const srcMask=(1n<<BigInt(q))-1n,dstMask=(1n<<BigInt(r))-1n;
  const pairs=[...basis.values()].map(v=>({
    a:{x:v.a&srcMask,z:v.a>>BigInt(q),n:q},b:{x:v.b&dstMask,z:v.b>>BigInt(r),n:r}
  }));
  for(let i=0;i<pairs.length;i++)for(let j=0;j<i;j++)
    assert.equal(anti(pairs[i].a,pairs[j].a),anti(pairs[i].b,pairs[j].b));
  return {dimension:pairs.length,checkedSymplecticBasisPairs:pairs.length*(pairs.length-1)/2,
    sha256:crypto.createHash('sha256').update([...basis.values()].map(v=>v.a.toString(16)+':'+v.b.toString(16)).join('\n')).digest('hex')};
}
// Q(sqrt(2)) arithmetic with integer coefficients, used without division.
const add=(x,y)=>[x[0]+y[0],x[1]+y[1]];
const mul=(x,y)=>[x[0]*y[0]+2n*x[1]*y[1],x[0]*y[1]+x[1]*y[0]];
const neg=x=>[-x[0],-x[1]];
const cadd=(x,y)=>[add(x[0],y[0]),add(x[1],y[1])];
const cmul=(x,y)=>[add(mul(x[0],y[0]),neg(mul(x[1],y[1]))),add(mul(x[0],y[1]),mul(x[1],y[0]))];
const conj=x=>[x[0],neg(x[1])];
const zero=()=>[[0n,0n],[0n,0n]];
const phase=(v,k)=> k===0?v:k===1?[neg(v[1]),v[0]]:k===2?[neg(v[0]),neg(v[1])]:[v[1],neg(v[0])];
function expectationNumerator(v,word) {
  let sum=zero();
  for(let j=0;j<v.length;j++) {
    let k=j,p=0;
    for(let b=0;b<word.length;b++) {
      const bit=(j>>(word.length-1-b))&1, t=word[b];
      if(t==='X'||t==='Y') k^=1<<(word.length-1-b);
      if(t==='Z') p+=2*bit;
      if(t==='Y') p+=bit?3:1;
    }
    sum=cadd(sum,cmul(conj(v[k]),phase(v[j],p%4)));
  }
  return sum;
}

function run() {
  const started=new Date().toISOString();
  const cases=smallGraphs(4), flags={'00':0,'01':0,'10':0,'11':0};
  for(const g of cases) {
    const a=invariant(g.a);
    assert.deepEqual(a,invariant(g.a,rankDense));
    assert.equal(a.rank%2,0);
    assert.equal(a.flag,radicalFlagBrute(g.a));
  }
  for(const g of cases) for(const h of cases) {
    const a=invariant(g.a),b=invariant(h.a),c=invariant(lex(g.a,h.a),rankDense);
    assert.equal(c.rank,a.n*b.rank+b.flag*a.rank,JSON.stringify({g,h,c}));
    assert.equal(c.flag,a.flag*b.flag);
    flags[String(a.flag)+String(b.flag)]++;
  }
  let rng=0x21fa981b;
  function rnd() {rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return rng>>>0;}
  function randomGraph(n) {
    const a=Array.from({length:n},()=>Array(n).fill(0));
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)a[i][j]=a[j][i]=rnd()&1;
    return a;
  }
  for(let c=0;c<120;c++) {
    const g=randomGraph(1+rnd()%10),h=randomGraph(1+rnd()%10),a=invariant(g),b=invariant(h);
    const actual=invariant(lex(g,h),rankDense);
    assert.equal(actual.rank,a.n*b.rank+b.flag*a.rank);
    assert.equal(actual.flag,a.flag*b.flag);
  }
  const wrongFormulaWitnesses=[];
  for(const [name,g,h,wrong] of [
    ['omit flag term',graph(2,1),graph(1,0),(a,b)=>a.n*b.rank],
    ['always add outer rank',graph(2,1),graph(2,1),(a,b)=>a.n*b.rank+a.rank],
    ['reverse outer and inner roles',graph(2,1),graph(2,0),(a,b)=>b.n*a.rank+a.flag*b.rank],
  ]) {
    const a=invariant(g),b=invariant(h),actual=invariant(lex(g,h)).rank,predicted=wrong(a,b);
    assert.notEqual(actual,predicted);
    wrongFormulaWitnesses.push({name,outer:a,inner:b,actual,incorrectPrediction:predicted});
  }
  const seedWords=['ZZI','ZII','IXI','XII','XZX','YZZ','YYY'];
  const seed=seedWords.map(pauliBits), seedGraph=pauliGraph(seed);
  assert.deepEqual(invariant(seedGraph),{n:7,rank:6,flag:1});
  assert(seedGraph.every((row,i)=>row.reduce((a,b)=>a+b,0)===4));
  // The complement is connected and 2-regular, hence C7.
  const seen=new Set([0]),queue=[0];
  for(const i of queue) for(let j=0;j<7;j++)if(i!==j&&!seedGraph[i][j]&&!seen.has(j)){seen.add(j);queue.push(j);}
  assert.equal(seen.size,7);
  const v=[
    [[-1n,0n],[1n,0n]],[[0n,-1n],[0n,0n]],[[1n,0n],[1n,0n]],[[0n,0n],[0n,-1n]],
    [[2n,1n],[0n,0n]],[[1n,1n],[-1n,-1n]],[[0n,-1n],[0n,0n]],[[-1n,0n],[1n,0n]]
  ];
  const norm=expectationNumerator(v,'III');
  assert.deepEqual(norm,[[24n,8n],[0n,0n]]);
  const seedMoments=seedWords.map(word=>({word,numerator:expectationNumerator(v,word)}));
  for(const e of seedMoments) {
    assert.deepEqual(e.numerator[1],[0n,0n]);
    assert.deepEqual(add(mul([7n,0n],e.numerator[0]),mul([1n,2n],norm[0])),[0n,0n]);
  }
  const powers=[];
  let p=seed,a=seedGraph;
  for(let m=1;m<=3;m++) {
    if(m>1){p=pauliLex(seed,p);a=lex(seedGraph,a);}
    assert.equal(p.length,7**m);
    assert.equal(p[0].n,(7**m-1)/2);
    assert.equal(new Set(p.map(s=>s.x.toString(16)+':'+s.z.toString(16))).size,p.length);
    assert(p.every(s=>s.x!==0n||s.z!==0n));
    const actual=pauliGraph(p);
    assert.deepEqual(actual,a);
    const iv=invariant(actual);
    assert.equal(iv.rank,7**m-1);assert.equal(iv.flag,1);
    powers.push({m,vertices:p.length,adjacencyRank:iv.rank,flag:iv.flag,
      qubits:p[0].n,distinctUnsignedNonidentity:true,
      checkedPauliPairs:p.length*(p.length-1)/2,
      stateBlocks:(7**m-1)/6,absoluteExpectation:`((1+2sqrt(2))/7)^${m}`});
  }
  // Extra family checks for odd anti-cycles: rank N-1 or N-3 according to N mod 3.
  for(let n=5;n<=35;n+=2) {
    const v=invariant(complementCycle(n));
    assert.equal(v.rank,n-(n%3===0?3:1));assert.equal(v.flag,1);
  }
  const labels36=[2,9,12,16,29,30,42,44,47,61,65,71,74,88,98,118,129,150,157,158,161,164,170,187,194,196,204,211,214,216,221,222,228,245,248,253];
  const seed36=labels36.map(v=>({x:BigInt(v&15),z:BigInt(v>>4),n:4})),graph36=pauliGraph(seed36);
  assert.deepEqual(invariant(graph36),{n:36,rank:8,flag:0});
  const Q36={x:1n,z:7n,n:4};
  assert(seed36.every(p=>anti(p,Q36)===1));
  assert.equal(rankBits(seed36.map(p=>Array.from({length:8},(_,i)=>Number(((p.x|(p.z<<4n))>>BigInt(i))&1n)))),8);
  const compressed=compressedLex(graph36,seed36,Q36),expected36=lex(graph36,graph36);
  assert.equal(compressed.labels.length,1296);assert.equal(compressed.labels[0].n,144);
  assert.equal(new Set(compressed.labels.map(p=>p.x.toString(16)+':'+p.z.toString(16))).size,1296);
  assert(compressed.labels.every(p=>anti(p,compressed.Q)===1));
  for(let i=0;i<1296;i++)for(let j=0;j<=i;j++)assert.equal(anti(compressed.labels[i],compressed.labels[j]),expected36[i][j]);
  const compressedInvariant=invariant(expected36);
  assert.deepEqual(compressedInvariant,{n:1296,rank:288,flag:0});
  const ordinary36=pauliLex(seed36,seed36),spanMap=checkSpanIsometry(ordinary36,compressed.labels);
  assert.equal(ordinary36[0].n,148);assert.equal(spanMap.dimension,288);
  return {status:'PASS',started,completed:new Date().toISOString(),
    theorem:'rank(G[H])=|G| rank(H)+flag(H) rank(G); flag(G[H])=flag(G) flag(H)',
    field:'GF(2)',graphScope:'nonempty finite simple graphs',
    graphOracle:'input BigInt row reduction; product independently reduced as a dense binary matrix',
    exhaustive:{maxVerticesPerFactor:4,labeledGraphs:cases.length,orderedPairs:cases.length**2,flagPairs:flags},
    randomized:{cases:120,maxVerticesPerFactor:10,seed:'0x21fa981b'},
    wrongFormulaWitnesses,
    seed:{words:seedWords,unnormalizedNormSquared:['24','8'],fieldConvention:'a+b sqrt(2)',
      expectationNumerators:seedMoments.map(e=>({word:e.word,real:e.numerator[0].map(String),imag:e.numerator[1].map(String)})),
      exactExpectedValue:'-(1+2sqrt(2))/7'},powers,
    oddAntiCycleChecks:{oddOrdersFrom:5,oddOrdersThrough:35,count:16},
    seed36:{labels:labels36,encoding:'low 4 bits x; high 4 bits z',rank:8,flag:0,
      commonAnticommutingPauli:{label:113,x:1,z:7},
      allPowers:{vertices:'36^m',rank:'8*36^(m-1)',minimumDistinctPauliQubits:'4*36^(m-1)'},
      checkedCompressedSquare:{vertices:1296,qubits:144,rank:288,flag:0,
        distinctUnsignedNonidentity:true,checkedUnorderedPairs:839160},
      ordinaryTreeSquare:{qubits:148,labelSpanDimension:spanMap.dimension,spanIsometry:spanMap,
        spectatorQubitsAfterClifford:4},
      stateCompression:'The nondegenerate-span proof gives Clifford plus partial-trace compression preserving every selected absolute expectation. The compressed state need not be product or pure.',
      warning:'Direct substitution of the old seed product state into the compressed labels is not the proved state compression.'},
    boundaries:['Rank/2 is always a Pauli-qubit lower bound.',
      'Rank/2 sufficiency for arbitrary labeled vertices permits repeated Pauli labels.',
      'Distinct unsigned labels need an additional argument; explicitly checked and proved for anti-C7 powers.',
      'No universal finite power exponent or tomography open question is solved here.'],
    sources:[
      'https://arxiv.org/html/2511.13531v1#A1.SS3',
      'https://arxiv.org/html/2608.20113#S4.SS4',
      'https://arxiv.org/html/2608.20113#A1',
      'https://doi.org/10.1007/s00200-016-0310-y'
    ],
    scriptSha256:crypto.createHash('sha256').update(fs.readFileSync(__filename)).digest('hex')};
}
module.exports={rankBits,rankDense,invariant,lex,pauliBits,anti,pauliLex,compressedLex,checkSpanIsometry,run};
if(require.main===module) {
  try {
    const result=run(),file=process.argv[2]||path.join(__dirname,'lex_pauli_qubits_checks.json');
    fs.writeFileSync(file,JSON.stringify(result,null,2)+'\n');
    console.log(JSON.stringify({status:result.status,orderedPairs:result.exhaustive.orderedPairs,
      randomCases:result.randomized.cases,powers:result.powers,output:path.resolve(file)},null,2));
  } catch(e) {console.error(e.stack);process.exitCode=1;}
}
