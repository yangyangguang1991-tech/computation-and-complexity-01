'use strict';
const runDir=require('node:path').resolve(process.env.RESEARCH_RUN_DIR||require('node:path').join(__dirname,'../work/compiler-reproduction'));require('node:fs').mkdirSync(runDir,{recursive:true});

const fs=require('node:fs');
const s=require('./beta_or_search.cjs');
const {maximalIndependentSets}=require('./beta_three_bases_lp.cjs');
const coordinates=[[9.027,84.238],[122.051,8.891],[159.723,159.59],[9.027,159.59],[46.699,8.891],[159.723,84.238],[46.699,121.914],[122.051,121.914]];
const edges=[[0,3],[0,4],[0,5],[0,6],[1,4],[1,5],[1,7],[2,5],[2,6],[2,7],[3,6],[3,7],[4,6],[5,7],[6,7]];
const A=Array.from({length:8},()=>Array(8).fill(0));for(const[i,j]of edges)A[i][j]=A[j][i]=1;
function partitions(cliques){const p=Array(8).fill(0),out=[];function go(i){if(i===8){out.push(Array.from({length:3},(_,c)=>p.map((x,j)=>x===c?j:-1).filter(j=>j>=0)));return;}for(let c=0;c<3;c++){if(p.slice(0,i).some((x,j)=>x===c&&A[i][j]!==Number(c<cliques)))continue;p[i]=c;go(i+1);}}go(0);return out;}
const sets=maximalIndependentSets(A),weights=[1,1,1,1,1,1,2,2],alpha=Math.max(...sets.map(v=>v.reduce((t,i)=>t+weights[i],0))),rep=s.represent(A),weighted={...rep,ops:rep.ops.flatMap((p,i)=>Array(weights[i]).fill(p))};
const data={source:'https://arxiv.org/html/2511.13531v1/basicghs.svg',sourcePanel:'a, first SVG clip group',vertexCoordinates:coordinates,edges,graph:A,weights,alpha,maximalIndependentSets:sets,partitions:Array.from({length:4},(_,cliques)=>({cliques,count:partitions(cliques).length,example:partitions(cliques)[0]})),qubits:rep.n,labels:rep.labels};
console.log(JSON.stringify(data));let best={value:0};
for(let i=0;i<Number(process.argv[2]||256);i++){const z=s.optimize(weighted,{maxIterations:600});if(z.value>best.value){best={...z,trial:i};console.log(JSON.stringify({trial:i,best:z.value}));}}
fs.writeFileSync(require('node:path').join(runDir,'g8_witness.json'),JSON.stringify({...data,best},null,2));
