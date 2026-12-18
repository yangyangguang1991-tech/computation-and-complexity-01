'use strict';
// Finite floating-point exploration only. Output is not a beta upper bound.
const fs=require('node:fs'),path=require('node:path'),s=require('./beta_or_search.cjs');
const runDir=path.resolve(process.env.RESEARCH_RUN_DIR||path.join(__dirname,'../work/graph-reproduction'));fs.mkdirSync(runDir,{recursive:true});
const c=require('./weighted_subdivision_certificate.json').counterexample,A=Array.from({length:9},()=>Array(9).fill(0));for(const[i,j]of c.edges)A[i][j]=A[j][i]=1;
const rep=s.represent(A),ratios=[0,.02,.05,.08,.09,.093,.094,.10,.12,.15,.20,.30,.50,1],starts=Number(process.argv[2]||32),records=[];let previous;
for(const t of ratios){const weights=[...Array(7).fill(1),t,t],weighted={...rep,ops:rep.ops.map((p,i)=>({...p,sgn:Float64Array.from(p.sgn,x=>x*Math.sqrt(weights[i]))}))},runs=[];let best;
for(let i=0;i<starts;i++){const r=s.optimize(weighted,{maxIterations:650,initial:i===0&&previous?previous:undefined});runs.push({start:i,value:r.value,residual:r.residual,iterations:r.iterations});if(!best||r.value>best.value)best=r;}
previous=best.state;const row={t,classicalValue:2+t,lowerBound:best.value,quantumGapLower:best.value-(2+t),runs,best};records.push(row);console.log(JSON.stringify({t,alpha:2+t,betaLower:best.value,gap:row.quantumGapLower}));}
const log={status:'EXPLORATORY_ONLY',method:'Fixed nine-vertex graph; real parameter t; scaled Hermitian Paulis; seeded multistart Riemannian conjugate gradient. No global optimality or phase transition is certified.',optimizerProcessSeed:'0x8a47c521',startsPerRatio:starts,representation:{qubits:rep.n,labels:rep.labels},records};fs.writeFileSync(path.join(runDir,'weighted_subdivision_exploration.json'),JSON.stringify(log,null,2));
