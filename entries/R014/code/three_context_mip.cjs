'use strict';
const runDir=require('node:path').resolve(process.env.RESEARCH_RUN_DIR||require('node:path').join(__dirname,'../work/compiler-reproduction'));require('node:fs').mkdirSync(runDir,{recursive:true});

const fs=require('node:fs'),s=require('./beta_or_search.cjs'),{pauliGraph,maximalIndependentSets}=require('./beta_three_bases_lp.cjs');
function pop(a){let k=0;while(a){a&=a-1;k++;}return k;}
function physicalRep(n,labels){let d=2**n;return{n,d,labels,ops:labels.map(p=>{const phase=pop(p.x&p.z)%4;return{...p,imag:phase&1,sgn:Int8Array.from({length:d},(_,b)=>((pop(b&p.z)%2)^(phase>>1))?-1:1)};})};}
async function main(){const n=3,labels=Array.from({length:4**n-1},(_,i)=>({x:(i+1)&7,z:(i+1)>>3})),A=pauliGraph(labels),sets=maximalIndependentSets(A),rep=physicalRep(n,labels),GLPK=(await import(require('node:url').pathToFileURL(process.env.GLPK_MODULE||require('node:path').resolve(__dirname,'../work/lp/node_modules/glpk.js/dist/glpk.js')).href)).default,g=await GLPK();
 const common=sets.map((set,k)=>({name:'stable'+k,vars:set.map(i=>({name:'w'+i,coef:1})),bnds:{type:g.GLP_UP,lb:0,ub:1}}));
 common.push({name:'three_contexts',vars:sets.map((_,k)=>({name:'z'+k,coef:1})),bnds:{type:g.GLP_UP,lb:0,ub:3}});
 for(let i=0;i<labels.length;i++)common.push({name:'covered'+i,vars:[{name:'w'+i,coef:1},...sets.flatMap((t,k)=>t.includes(i)?[{name:'z'+k,coef:-1}]:[])],bnds:{type:g.GLP_UP,lb:0,ub:0}});
 const maxWeight=Number(process.argv[3]||1),bounds=labels.map((_,i)=>({name:'w'+i,type:g.GLP_DB,lb:0,ub:maxWeight})),binaries=sets.map((_,i)=>'z'+i),logs=[];
 const input=[['G8-optimum',require('./compiler_exploration_inputs.json').g8BestState],['antiC7-optimum',require('./compiler_exploration_inputs.json').antiC7BestState],['G8-integer',[0,3,-1,-1,-2,1,2,-1,...Array(8).fill(0)]]];
 let seed=0x47c831af;function random(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)/2**32;}
 for(let i=0;i<3;i++)input.push(['random-'+i,Array.from({length:16},()=>random()-.5)]);
 console.log(JSON.stringify({n,vertices:labels.length,maximalCommutingContexts:sets.length}));
 for(const[name,a]of input){let state=Array.from(a),norm=Math.sqrt(state.reduce((v,x)=>v+x*x,0));state=state.map(x=>x/norm);const q=s.expectations(rep,state).map(x=>x*x),started=Date.now();
 const solution=g.solve({name:'three_contexts_support',objective:{direction:g.GLP_MAX,name:'violation',vars:q.map((coef,i)=>({name:'w'+i,coef}))},subjectTo:common,bounds,binaries},{msglev:g.GLP_MSG_OFF,presol:true,tmlim:Number(process.argv[2]||15),mipgap:0.00001}).result;
 const selected=sets.filter((_,i)=>solution.vars['z'+i]>.5),weights=labels.map((_,i)=>solution.vars['w'+i]),row={name,objective:solution.z,status:solution.status,elapsedMs:Date.now()-started,selectedContexts:selected,weights,state};logs.push(row);console.log(JSON.stringify({name,objective:row.objective,status:row.status,elapsedMs:row.elapsedMs}));
 if(solution.z>1+1e-6){fs.writeFileSync(require('node:path').join(runDir,'three_context_mip_candidate.json'),JSON.stringify({n,labels,graph:A,maximalIndependentSets:sets,...row},null,2));break;}
 }
 fs.writeFileSync(require('node:path').join(runDir,'three_context_mip_'+(maxWeight===1?'log':'capped_log')+'.json'),JSON.stringify({method:'Floating-point MILP support selection at fixed states, at most three maximal commuting contexts; time-limited, not a proof',maxWeight,constants:{optimal:g.GLP_OPT,feasible:g.GLP_FEAS,undefined:g.GLP_UNDEF},vertices:labels.length,contexts:sets.length,logs},null,2));}
if(require.main===module)main().catch(e=>{console.error(e);process.exitCode=1;});
module.exports={physicalRep};
