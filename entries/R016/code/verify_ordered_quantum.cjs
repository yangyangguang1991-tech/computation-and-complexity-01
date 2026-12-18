'use strict';
// Exact tensor-Pauli arithmetic, independent of beta_or_search.cjs's operator action.
const fs=require('node:fs'),path=require('node:path'),v=require('./verify_ordered_stretch.cjs');
const need=(b,m)=>{if(!b)throw Error(m);};
function parity(x){let p=0;while(x){p^=1;x&=x-1;}return p;}
function verifyExample(c){
  const g=v.structure(c.d),q=c.qubits;need(Number.isInteger(q)&&q>=1&&q<=12,'Qubit bound');
  const dim=2**q,labels=c.pauliLabels;need(labels.length===g.n,'Pauli count');
  for(const p of labels)need(Number.isInteger(p.x)&&Number.isInteger(p.z)&&p.x>=0&&p.z>=0&&p.x<dim&&p.z<dim,'Invalid Pauli bit mask');
  const edges=new Set(g.edges.map(([i,j])=>[i,j].sort((a,b)=>a-b).join(',')));
  for(let i=0;i<g.n;i++)for(let j=0;j<i;j++)need((parity(labels[i].x&labels[j].z)^parity(labels[i].z&labels[j].x))===Number(edges.has([j,i].join(','))),'Wrong commutation graph');
  let norm=0n;const means=Array(g.n).fill(0n);need(Array.isArray(c.states)&&c.states.length>0,'Missing state components');
  for(const raw of c.states){need(raw.length===2*dim,'State dimension');const a=raw.map(BigInt);norm+=a.reduce((s,z)=>s+z*z,0n);
    for(let k=0;k<labels.length;k++){const p=labels[k];let real=0n,imaginary=0n;
      for(let b=0;b<dim;b++){let target=b,cr=1n,ci=0n;
        for(let bit=0;bit<q;bit++){const x=p.x>>bit&1,z=p.z>>bit&1,s=(b>>bit&1)?-1n:1n;if(x)target^=1<<bit;
          if(z&&!x){cr*=s;ci*=s;}else if(x&&z){const old=cr;cr=-s*ci;ci=s*old;}}
        const ur=cr*a[b]-ci*a[b+dim],ui=ci*a[b]+cr*a[b+dim];
        real+=a[target]*ur+a[target+dim]*ui;imaginary+=a[target]*ui-a[target+dim]*ur;}
      need(imaginary===0n,'Hermitian expectation has imaginary part');means[k]+=real;}}
  need(norm>0n&&String(norm)===c.norm,'State normalization');need(JSON.stringify(means.map(String))===JSON.stringify(c.expectationNumerators),'Incorrect exact Pauli expectations');
  need(c.point.d===c.d&&c.point.denominator===String(norm*norm)&&JSON.stringify(c.point.numerators)===JSON.stringify(means.map(x=>String(x*x))),'Incorrect squared-expectation point');
  need(c.law.d===c.d&&c.law.denominator===c.point.denominator&&JSON.stringify(c.law.numerators)===JSON.stringify(c.point.numerators),'Law is for another point');
  const r=v.verifyLaw(c.law);return{qubits:q,vertices:g.n,patterns:r.patterns,components:c.states.length};
}
function run(){const a=JSON.parse(fs.readFileSync(path.join(__dirname,'ordered_stretch_quantum_examples.json'),'utf8'));return{status:'PASS',examples:a.map(verifyExample),scope:'Exact tensor-matrix calculation and independent-set laws; no floating-point optimization.'};}
if(require.main===module)console.log(JSON.stringify(run()));module.exports={verifyExample,run};
