"use strict";
// Heuristic only. Any zero-defect output is separately checkable on each edge.
const fs = require("node:fs");
const path = require("node:path");
const here=__dirname;
const rngState={v:71372116};
function random(n){let x=rngState.v;x^=x<<13;x^=x>>>17;x^=x<<5;rngState.v=x>>>0;return rngState.v%n;}
function shuffle(values){for(let i=values.length-1;i>0;i--){const j=random(i+1);[values[i],values[j]]=[values[j],values[i]];}return values;}
function records(file){return fs.readFileSync(path.join(here,file),"utf8").trim().split(/\r?\n/).map(line=>line.trim().split(/\s+/));}
const seeds13=records("critical_ca_13_2_9_3.txt"), seeds14=records("critical_ca_14_2_10_3.txt");
function search(n, restarts, steps) {
 const edges=[], nbr=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++)for(let d=1;d<=6;d++){
  const j=(i+d)%n, id=edges.length; edges.push([i,j]);
  nbr[i].push([id,j,true]);nbr[j].push([id,i,false]);
 }
 let record=Infinity, witness=null, moves=0;
 const chart=new Int8Array(13*n), count=new Int8Array(9*edges.length);
 const tabu=new Int32Array(3*chart.length);
 function score(){
  count.fill(0);for(let id=0;id<edges.length;id++){
   const [u,v]=edges[id];for(let t=0;t<13;t++)count[9*id+3*chart[t*n+u]+chart[t*n+v]]++;
  }return count.reduce((sum,value)=>sum+(value===0),0);
 }
 function change(t,u,next,except,commit){
  const ix=t*n+u, before=chart[ix];if(before===next)return 0;
  let diff=0;for(const [id,v,first] of nbr[u])if(id!==except){
    const other=chart[t*n+v];const old=9*id+(first?3*before+other:3*other+before);
    const after=9*id+(first?3*next+other:3*other+next);
    diff+=(count[old]===1)-(count[after]===0);
    if(commit){count[old]--;count[after]++;}
  }if(commit)chart[ix]=next;return diff;
 }
 for(let attempt=0;attempt<restarts && record;attempt++){
  const source=attempt%4!==3?seeds14[random(seeds14.length)]:seeds13[random(seeds13.length)];
  const rows=shuffle(Array.from({length:source.length},(_,i)=>i)).slice(0,13);
  const cols=shuffle(Array.from({length:source[0].length},(_,i)=>i));
  for(let t=0;t<13;t++)for(let i=0;i<n;i++)chart[t*n+i]=Number(source[rows[t]][cols[i%cols.length]]);
  let loss=score(), last=0, local=loss;tabu.fill(0);
  for(let step=1;step<=steps;step++){
   if(loss<record){record=loss;witness=Array.from({length:13},(_,t)=>Array.from(chart.subarray(t*n,(t+1)*n)).join(""));if(!record)break;}
   moves++;
   if(step-last>220){
    for(let k=0;k<5+random(7);k++)change(random(13),random(n),random(3),-1,true);
    loss=score();local=loss;last=step;
   }
   let want=random(count.length);while(count[want])want=(want+1)%count.length;
   const id=Math.floor(want/9), pair=want%9,a=Math.floor(pair/3),b=pair%3,[u,v]=edges[id];
   let pick=-1,best=1e9,ties=0;
   for(let t=0;t<13;t++){
    const bu=chart[t*n+u],bv=chart[t*n+v];
    const dt=change(t,u,a,id,false)+change(t,v,b,id,false)+(count[9*id+3*bu+bv]===1)-1;
    const blocked=(bu!==a&&tabu[3*(t*n+u)+a]>step)||(bv!==b&&tabu[3*(t*n+v)+b]>step);
    const rank=dt+(blocked&&loss+dt>=local?6:0);
    if(rank<best){pick=t;best=rank;ties=1;}else if(rank===best && random(++ties)===0)pick=t;
   }
   for(const [site,val] of [[u,a],[v,b]]){const old=chart[pick*n+site];if(old!==val){
    tabu[3*(pick*n+site)+old]=step+2+random(12);loss+=change(pick,site,val,-1,true);}}
   if(loss<local){last=step;local=loss;}
  }
 }
 return {n,restarts,steps,moves,missingOrderedPairs:record,rows:witness};
}
const n=Number(process.argv[2]),restarts=Number(process.argv[3])||48, steps=Number(process.argv[4])||2400;
const ans=search(n,restarts,steps);
fs.writeFileSync(path.join(here,"critical_search_"+n+".json"),JSON.stringify(ans,null,2));
console.log(n,ans.missingOrderedPairs,ans.moves);
