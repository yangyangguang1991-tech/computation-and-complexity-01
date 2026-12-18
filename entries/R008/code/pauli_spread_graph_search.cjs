"use strict";
const fs=require('node:fs'),path=require('node:path');
// Two anticommuting Pauli images, modulo independent output one-qubit Cliffords.
// Local types: 0=(I,I), 1=(X,I), 2=(I,X), 3=(X,X), 4=(X,Z).
const canonical=[[0,0],[1,0],[0,1],[1,1],[1,2]];
const symp=(a,b)=>((a&1)*((b>>1)&1)+((a>>1)&1)*(b&1))%2;
const type=(a,b)=>!a?(!b?0:2):(!b?1:(a===b?3:4));
const transitions=Array.from({length:25},()=>[]);
for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let p=1;p<=3;p++)for(let q=1;q<=3;q++){
 const v=canonical[a].slice(),w=canonical[b].slice();
 for(let k=0;k<2;k++)if(symp(v[k],p)^symp(w[k],q)){v[k]^=p;w[k]^=q;}
 const c=type(...v),d=type(...w),key=c*5+d;if(!transitions[a*5+b].some(x=>x.key===key))transitions[a*5+b].push({key,c,d,p,q});
}
function solve(n,edges,root){
 const base=Array.from({length:n},(_,i)=>5**i),N=5**n,start=4*base[root],target=base.reduce((s,b)=>s+4*b,0);
 const distance=new Int16Array(N).fill(-1),parent=new Int32Array(N).fill(-1),operation=new Int16Array(N).fill(-1),queue=new Int32Array(N);let head=0,tail=1;queue[0]=start;distance[start]=0;
 while(head<tail){const s=queue[head++];if(s===target)break;for(let j=0;j<edges.length;j++){const[a,b]=edges[j],x=Math.floor(s/base[a])%5,y=Math.floor(s/base[b])%5;for(let k=0;k<transitions[x*5+y].length;k++){const t=transitions[x*5+y][k],z=s+(t.c-x)*base[a]+(t.d-y)*base[b];if(distance[z]<0){distance[z]=distance[s]+1;parent[z]=s;operation[z]=j*16+k;queue[tail++]=z;}}}}
 let v=target,word=[];if(distance[target]>=0)while(v!==start){const u=parent[v],op=operation[v],j=Math.floor(op/16),k=op%16,[a,b]=edges[j],x=Math.floor(u/base[a])%5,y=Math.floor(u/base[b])%5,t=transitions[x*5+y][k];word.push({edge:[a,b],axes:[t.p,t.q],before:[x,y],after:[t.c,t.d]});v=u;}word.reverse();
 return{n,edges,root,minimumCnot:distance[target],treeCutLowerBound:edges.length===n-1?2*(n-1):null,generalLowerBound:3*(n-1)/2,visited:tail,word};
}
if(require.main===module){const reports=[];for(const n of[3,5,7]){const chain=Array.from({length:n-1},(_,i)=>[i,i+1]),star=Array.from({length:n-1},(_,i)=>[0,i+1]);for(const [shape,edges] of[['chain',chain],['star',star]])for(const root of [...new Set([0,1,Math.floor(n/2)])]){const r={shape,...solve(n,edges,root)};reports.push(r);console.log(JSON.stringify({...r,word:undefined}));}}fs.writeFileSync(path.join(__dirname,'pauli_spread_trees_results.json'),JSON.stringify({reports,transitions},null,2));}
module.exports={solve,transitions};
