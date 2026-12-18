'use strict';
const runDir=require('node:path').resolve(process.env.RESEARCH_RUN_DIR||require('node:path').join(__dirname,'../work/compiler-reproduction'));require('node:fs').mkdirSync(runDir,{recursive:true});

const fs=require('node:fs'),s=require('./beta_or_search.cjs'),{physicalRep}=require('./three_context_mip.cjs'),{pauliGraph,maximalIndependentSets}=require('./beta_three_bases_lp.cjs');
const capped=process.argv.includes('--capped'),data=require(require('node:path').join(runDir,capped?'three_context_mip_capped_log.json':'three_context_mip_log.json')),n=3,labels=Array.from({length:63},(_,i)=>({x:(i+1)&7,z:(i+1)>>3})),A=pauliGraph(labels),sets=maximalIndependentSets(A),rep=physicalRep(n,labels),log=[];
for(const row of data.logs){let weights=row.weights.map(x=>Math.round(x*420));let div=0;for(const w of weights){let a=div,b=w;while(b)[a,b]=[b,a%b];div=a;}if(div>1)weights=weights.map(x=>x/div);
const alpha=Math.max(...sets.map(v=>v.reduce((a,i)=>a+weights[i],0))),weighted={...rep,ops:rep.ops.flatMap((p,i)=>Array(weights[i]).fill(p))};let best;
for(let i=0;i<33;i++){const r=s.optimize(weighted,{initial:i===0?row.state:undefined,maxIterations:600});if(!best||r.value>best.value)best=r;}
const record={name:row.name,weights,alpha,starts:33,betaLower:best.value,ratio:best.value/alpha};log.push(record);console.log(JSON.stringify(record));if(best.value>alpha+1e-6){fs.writeFileSync(require('node:path').join(runDir,'three_context_optimized_candidate.json'),JSON.stringify({...record,labels,best,contexts:row.selectedContexts},null,2));break;}}
fs.writeFileSync(require('node:path').join(runDir,'three_context_optimized_'+(capped?'capped_log':'log')+'.json'),JSON.stringify({status:'EXPLORATORY_ONLY',records:log},null,2));
