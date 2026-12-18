'use strict';
const runDir=require('node:path').resolve(process.env.RESEARCH_RUN_DIR||require('node:path').join(__dirname,'../work/compiler-reproduction'));require('node:fs').mkdirSync(runDir,{recursive:true});

const fs=require('node:fs'),path=require('node:path'),s=require('./beta_or_search.cjs');
function parity(x){let p=0;while(x){x&=x-1;p^=1;}return p;}
function pauliGraph(labels){return labels.map(a=>labels.map(b=>parity(a.x&b.z)^parity(a.z&b.x)));}
function maximalIndependentSets(A){const n=A.length,full=(1n<<BigInt(n))-1n,neighbors=A.map((row,i)=>row.reduce((m,a,j)=>i!==j&&!a?m|(1n<<BigInt(j)):m,0n)),out=[];function pop(v){let n=0;while(v){v&=v-1n;n++;}return n;}function index(b){return b.toString(2).length-1;}function visit(R,P,X){if(!(P|X)){out.push(R);return;}let pivot=0,best=-1;for(let v=P|X;v;v&=v-1n){const j=index(v&-v),k=pop(P&neighbors[j]);if(k>best){best=k;pivot=j;}}for(let candidates=P&~neighbors[pivot];candidates;candidates&=candidates-1n){const b=candidates&-candidates,i=index(b);visit(R|b,P&neighbors[i],X&neighbors[i]);P&=~b;X|=b;}}
 visit(0n,full,0n);return out.map(m=>Array.from({length:n},(_,i)=>i).filter(i=>m&(1n<<BigInt(i))));}
function norm(v){const r=Math.sqrt(v.reduce((s,x)=>s+x*x,0));return v.map(x=>x/r);}
let seed=0x8a39127;function random(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)/2**32;}
async function main(){const n=Number(process.argv[2]||3),starts=Number(process.argv[3]||300),labels=Array.from({length:2**n-1},(_,i)=>({x:i+1,z:0})).concat(Array.from({length:2**n-1},(_,i)=>({x:0,z:i+1})),Array.from({length:2**n-1},(_,i)=>({x:i+1,z:i+1}))),A=pauliGraph(labels),rep=s.represent(A),sets=maximalIndependentSets(A),GLPK=(await import(require('node:url').pathToFileURL(process.env.GLPK_MODULE||require('node:path').resolve(__dirname,'../work/lp/node_modules/glpk.js/dist/glpk.js')).href)).default,g=await GLPK();
 console.log(JSON.stringify({n,vertices:A.length,qubits:rep.n,independentSets:sets.length,maxSize:Math.max(...sets.map(v=>v.length))}));
 const subjectTo=sets.map((set,i)=>({name:'i'+i,vars:set.map(j=>({name:'w'+j,coef:1})),bnds:{type:g.GLP_UP,lb:0,ub:1}})),bounds=A.map((_,i)=>({name:'w'+i,type:g.GLP_LO,lb:0,ub:0})),records=[];let maximum=0;
 for(let trial=0;trial<starts;trial++){let state=norm(Array.from({length:rep.d*2},()=>random()-.5));for(let iter=0;iter<8;iter++){const e=s.expectations(rep,state),q=e.map(x=>x*x),solution=g.solve({name:'separate',objective:{direction:g.GLP_MAX,name:'obj',vars:q.map((coef,i)=>({name:'w'+i,coef}))},subjectTo,bounds},{msglev:g.GLP_MSG_OFF,presol:true}).result;let weights=A.map((_,i)=>Math.round(420*solution.vars['w'+i]));
   let divisor=0;for(const w of weights){let a=divisor,b=w;while(b)[a,b]=[b,a%b];divisor=a;}if(divisor>1&&!process.argv.includes('--keep-lp-scale'))weights=weights.map(w=>w/divisor);
   const alpha=Math.max(...sets.map(v=>v.reduce((a,i)=>a+weights[i],0))),weighted={...rep,ops:rep.ops.flatMap((op,i)=>Array(weights[i]).fill(op))};if(alpha===0)break;
   // Rational LP vertices are converted to integral weights, and alpha is recomputed.
   const improved=s.optimize(weighted,{maxIterations:200,initial:state}),ratio=improved.value/alpha;maximum=Math.max(maximum,ratio);state=improved.state;
   if(ratio>1+1e-7){fs.writeFileSync(path.join(runDir,'beta_three_bases_witness.json'),JSON.stringify({n,trial,iter,graph:A,labels:rep.labels,weights,alpha,ratio,best:improved,originalLabels:labels},null,2));console.log(JSON.stringify({witness:true,n,trial,iter,ratio}));return;}
   if(iter===7)records.push({trial,ratio});
  }if(trial%20===0)console.log(JSON.stringify({trial,maximum}));}
 fs.writeFileSync(path.join(runDir,'beta_three_bases_'+n+'_log.json'),JSON.stringify({status:'NO_NUMERICAL_WITNESS',n,vertices:A.length,independentSets:sets.length,starts,maximum,records},null,2));console.log(JSON.stringify({complete:true,n,starts,maximum}));}
if(require.main===module)main().catch(e=>{console.error(e);process.exitCode=1;});
module.exports={maximalIndependentSets,pauliGraph};
