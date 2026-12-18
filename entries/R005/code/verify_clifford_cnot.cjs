// Exact finite certificate. Node.js, no dependencies, no floating point matrices.
// Qubit 1 is bit 0. Labels v = x + 2^n z. Pauli phases are immaterial to S.
const fs = require('node:fs');
const path = require('node:path');
const assert = require('node:assert/strict');
const n = 3, mask = 7;
function parity(a) { a ^= a >>> 4; return (0x6996 >>> (a & 15)) & 1; }
function pairing(v,p) { return parity(((v&mask)&(p>>>n)) ^ ((v>>>n)&(p&mask))); }
function transvection(v,p) { return pairing(v,p) ? v^p : v; }
function weight(v) { let x=(v&mask)|(v>>>n), w=0; while(x){w+=x&1;x>>>=1;} return w; }
function name(v) { let s='';for(let j=0;j<n;j++)s+=['I','X','Z','Y'][((v>>>j)&1)+2*((v>>>(n+j))&1)];return s; }
const full = Array.from({length:64},(_,i)=>i).filter(v=>weight(v)===3);
assert.equal(full.length,27);
const contribution=Array.from({length:64},(_,v)=>3**(3-weight(v)));
const gates=[];
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(const A of [1,2,3])for(const B of [1,2,3]){
  const p=((A&1)<<a)|((A>>>1)<<(n+a))|((B&1)<<b)|((B>>>1)<<(n+b));
  gates.push({a:a+1,b:b+1,p,pauli:name(p)});
}
assert.equal(gates.length,27);
const chain=gates.filter(g=>g.b-g.a===1);
assert.equal(chain.length,18);
function exhaustive(gateSet,depth) {
  let count=0,best=-1,bestWord=[]; const hist={};
  const layers=Array.from({length:depth+1},()=>new Uint8Array(27));layers[0].set(full);
  const word=[];
  function visit(k) {
    if(k===depth){count++;let s=0;for(const v of layers[k])s+=contribution[v];hist[s]=(hist[s]||0)+1;if(s>best){best=s;bestWord=word.slice();}return;}
    for(const g of gateSet){for(let j=0;j<27;j++)layers[k+1][j]=transvection(layers[k][j],g.p);word[k]=g.p;visit(k+1);}
  }
  visit(0);assert.equal(count,gateSet.length**depth);
  return {depth,gateAlphabet:gateSet.length,words:count,maxScore:best,bestWord:bestWord.map(name),histogram:hist};
}
function certificate(word) {
  const rows=full.map(v=>{let out=v;for(const p of word)out=transvection(out,p);return {input:name(v),outputIgnoringPhase:name(out),weight:weight(out),scoreContribution:contribution[out]};});
  return {pauliRotationsInTimeOrder:word.map(name),labels:word,score:rows.reduce((s,r)=>s+r.scoreContribution,0),rows};
}
// Every R(P)=exp(i*pi*P/4), P=A_a B_b, is one CNOT plus local Cliffords:
// chronological B_a^dagger, B_b^dagger, H_b, CNOT(a,b), H_b,
// S_a^dagger, S_b^dagger, B_a, B_b, with B_X=H, B_Y=S H, B_Z=I.
function expand(word){
 const operations=[];
 const append=(gate,q)=>operations.push({gate,qubits:[q]});
 for(let r=0;r<word.length;r++){
   const pauli=name(word[r]),active=[...pauli].map((a,i)=>({a,q:i+1})).filter(o=>o.a!=='I');
   assert.equal(active.length,2);const [a,b]=active;
   const before=o=>{if(o.a==='X')append('H',o.q);if(o.a==='Y'){append('Sdg',o.q);append('H',o.q);}};
   const after=o=>{if(o.a==='X')append('H',o.q);if(o.a==='Y'){append('H',o.q);append('S',o.q);}};
   operations.push({beginRotation:r+1,pauli});before(a);before(b);append('H',b.q);
   operations.push({gate:'CNOT',qubits:[a.q,b.q]});append('H',b.q);append('Sdg',a.q);append('Sdg',b.q);after(a);after(b);
 }
 return operations;
}
// Independent gate-level symplectic checks for the expanded H/S/CNOT words.
function applyElementary(v,op){
 let x=v&mask,z=v>>>n;
 if(!op.gate)return v;
 const a=op.qubits[0]-1;
 if(op.gate==='H'){const swap=((x>>>a)^(z>>>a))&1;x^=swap<<a;z^=swap<<a;}
 else if(op.gate==='S'||op.gate==='Sdg')z^=((x>>>a)&1)<<a;
 else if(op.gate==='CNOT'){const b=op.qubits[1]-1;x^=((x>>>a)&1)<<b;z^=((z>>>b)&1)<<a;}
 else throw new Error('Unknown gate');
 return x|(z<<n);
}
const allWord=[3,12,48,3],chainWord=[3,20,10,50,3];
function checkedWitness(word){const c=certificate(word),operations=expand(word);assert.equal(c.score,99);
 for(let v=0;v<64;v++){let a=v,b=v;for(const p of word)a=transvection(a,p);for(const op of operations)b=applyElementary(b,op);assert.equal(a,b,`Gate expansion mismatch at Pauli ${name(v)}`);}
 c.elementaryGatesInTimeOrder=operations;c.cnotCount=operations.filter(o=>o.gate==='CNOT').length;return c;
}
const report={scope:'Three-qubit ancilla-free CNOT + arbitrary one-qubit Clifford circuits, two-sided locally randomized full-support Pauli shadow score',normalization:'S=9^3*w=729*w; squared shadow norm C=729/S',
 allToAllLowerBound:[0,1,2,3].map(d=>exhaustive(gates,d)),
 chainLowerBound:[0,1,2,3,4].map(d=>exhaustive(chain,d)),
 allToAllWitness:checkedWitness(allWord),chainWitness:checkedWitness(chainWord),
 conclusion:{allToAllMinimumCNOT:4,chainMinimumCNOT:5,targetScore:99,squaredShadowNorm:'81/11'},
 warnings:['Not a proof for arbitrary single-qubit non-Clifford gates.','Not a solution for arbitrary block size.','Novelty beyond the cited source has not been established.']};
assert.deepEqual(report.allToAllLowerBound.map(r=>r.maxScore),[27,51,75,91]);
assert.deepEqual(report.chainLowerBound.map(r=>r.maxScore),[27,51,75,83,91]);
const dest=path.join(__dirname,'clifford_cnot_certificate.json');fs.writeFileSync(dest,JSON.stringify(report,null,2));
console.log(JSON.stringify({allToAll:report.allToAllLowerBound.map(r=>({depth:r.depth,words:r.words,max:r.maxScore})),chain:report.chainLowerBound.map(r=>({depth:r.depth,words:r.words,max:r.maxScore})),conclusion:report.conclusion,gateExpansionChecks:128,json:dest},null,2));
