'use strict';
const runDir=require('node:path').resolve(process.env.RESEARCH_RUN_DIR||require('node:path').join(__dirname,'../work/compiler-reproduction'));require('node:fs').mkdirSync(runDir,{recursive:true});

const fs=require('node:fs'),path=require('node:path'),s=require('./beta_or_search.cjs');
let seed=0x32b7a91d;function random(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)/4294967296;}
function independentWeight(graph,weights){const n=graph.length,adj=graph.map(row=>row.reduce((m,b,i)=>b?m|(1<<i):m,0));let best=0,bestMask=0;function visit(mask,total,selected){if(!mask){if(total>best){best=total;bestMask=selected;}return;}let upper=total;for(let m=mask;m;m&=m-1)upper+=weights[31-Math.clz32(m&-m)];if(upper<=best)return;let v=-1,degree=-1;for(let m=mask;m;m&=m-1){const i=31-Math.clz32(m&-m);let d=0;for(let b=adj[i]&mask;b;b&=b-1)d++;if(d>degree){degree=d;v=i;}}visit(mask&~(1<<v)&~adj[v],total+weights[v],selected|(1<<v));visit(mask&~(1<<v),total,selected);}visit((1<<n)-1,0,0);return{value:best,vertices:Array.from({length:n},(_,i)=>i).filter(i=>(bestMask>>i)&1)};}
function graphOfParts(sizes,cliques,p){const groups=sizes.flatMap((n,g)=>Array(n).fill(g)),N=groups.length;return{groups,graph:Array.from({length:N},()=>Array(N).fill(0)),fill(){for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)this.graph[i][j]=this.graph[j][i]=groups[i]===groups[j]?Number(groups[i]<cliques):Number(random()<p);return this;}}.fill();}
const log=[],count=Number(process.argv[2]||300),starts=Number(process.argv[3]||5);let witness;
const start=Date.now();for(let sample=0;sample<count;sample++){const cliques=sample%2,sizes=[[3,3,4],[4,4,4],[4,5,5],[5,5,5],[6,6,6]][Math.floor(sample/2)%5],p=[.35,.5,.65,.8][Math.floor(sample/10)%4],g=graphOfParts(sizes,cliques,p),rep=s.represent(g.graph),weights=g.groups.map(()=>sample%3===0?1:1+Math.floor(4*random())),alpha=independentWeight(g.graph,weights),weighted={...rep,ops:rep.ops.flatMap((op,i)=>Array(weights[i]).fill(op))};let best;
 for(let k=0;k<starts;k++){const r=s.optimize(weighted,{maxIterations:300});if(!best||r.value>best.value)best=r;if(best.value>alpha.value+1e-5)break;}
 const row={sample,cliques,sizes,p,weights,alpha:alpha.value,betaLower:best.value,gap:best.value-alpha.value,qubits:rep.n};log.push(row);
 if(sample%10===0||row.gap>1e-5)console.log(JSON.stringify(row));
 if(row.gap>1e-5){witness={...row,graph:g.graph,partition:g.groups,maximumIndependentSet:alpha.vertices,labels:rep.labels,best};fs.writeFileSync(path.join(runDir,'beta_three_parts_witness.json'),JSON.stringify(witness,null,2));break;}
}
fs.writeFileSync(path.join(runDir,'beta_three_parts_log.json'),JSON.stringify({status:witness?'NUMERICAL_CANDIDATE':'NO_NUMERICAL_WITNESS',seed:'0x32b7a91d',optimizerProcessSeed:'0x8a47c521',startsPerGraph:starts,elapsedMs:Date.now()-start,records:log},null,2));console.log(JSON.stringify({done:true,graphs:log.length,witness:!!witness,elapsedMs:Date.now()-start}));
module.exports={independentWeight};
