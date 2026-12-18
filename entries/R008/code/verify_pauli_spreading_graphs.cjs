"use strict";
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const {solve}=require('./pauli_spread_graph_search.cjs');
const canon=[[0,0],[1,0],[0,1],[1,1],[1,2]];
const kind=(a,b)=>!a?(!b?0:2):(!b?1:(a===b?3:4));
const anti=(a,b)=>a!==0&&b!==0&&a!==b;
const perms=[[0,1,2,3],[0,1,3,2],[0,2,1,3],[0,2,3,1],[0,3,1,2],[0,3,2,1]];
const gadgets={path:solve(3,[[0,1],[1,2]],0),fork:solve(3,[[0,1],[0,2]],0),triangle:solve(3,[[0,1],[0,2],[1,2]],0)};
assert.equal(gadgets.path.minimumCnot,4);assert.equal(gadgets.fork.minimumCnot,4);assert.equal(gadgets.triangle.minimumCnot,3);
function peel(n,edges,root){
 const adj=Array.from({length:n},()=>[]);for(const[a,b]of edges){adj[a].push(b);adj[b].push(a);}const active=new Set(Array.from({length:n},(_,i)=>i)),groups=[];
 while(active.size>1){const parent=new Int32Array(n).fill(-1),depth=new Int32Array(n),order=[root];parent[root]=root;
  for(const v of order)for(const u of adj[v])if(active.has(u)&&parent[u]<0){parent[u]=v;depth[u]=depth[v]+1;order.push(u);}assert.equal(order.length,active.size);
  let chosen=-1,children=[];for(const v of order){const kids=adj[v].filter(u=>active.has(u)&&parent[u]===v&&u!==root);if(kids.length&& (chosen<0||depth[v]>depth[chosen])){chosen=v;children=kids;}}
  assert(chosen>=0);for(const u of children)assert.equal(adj[u].filter(v=>active.has(v)).length,1);
  if(children.length>=2){const[a,b]=children;groups.push({type:'fork',sites:[chosen,a,b]});active.delete(a);active.delete(b);}
  else{assert.notEqual(chosen,root);const child=children[0];groups.push({type:'path',sites:[parent[chosen],chosen,child]});active.delete(chosen);active.delete(child);}
 }
 return groups.reverse();
}
function construct(n,edges,root,complete=false){
 assert(n%2===1);const legal=new Set(edges.map(([a,b])=>[Math.min(a,b),Math.max(a,b)].join(',')));
 const cols=Array.from({length:2*n},(_,j)=>Array.from({length:n},(_,i)=>i===j%n?(j<n?1:2):0));
 const groups=complete?(()=>{const others=Array.from({length:n},(_,i)=>i).filter(i=>i!==root);return Array.from({length:(n-1)/2},(_,j)=>({type:'triangle',sites:[root,others[2*j],others[2*j+1]]}));})():peel(n,edges,root);
 const operations=[];
 for(const group of groups)for(const g of gadgets[group.type].word){const a=group.sites[g.edge[0]],b=group.sites[g.edge[1]],[p,q]=g.axes;
  assert(legal.has([Math.min(a,b),Math.max(a,b)].join(',')));
  for(const c of cols)if(anti(c[a],p)!==anti(c[b],q)){c[a]^=p;c[b]^=q;}
  operations.push({type:'rotation',sites:[a,b],axes:[p,q]});
  for(const v of[a,b]){const x=cols[root][v],z=cols[root+n][v],t=kind(x,z),P=perms.find(P=>P[x]===canon[t][0]&&P[z]===canon[t][1]);assert(P);
   if(P.some((x,i)=>x!==i)){for(const c of cols)c[v]=P[c[v]];operations.push({type:'local',site:v,permutation:P});}
  }
 }
 assert(cols[root].every(x=>x===1));assert(cols[root+n].every(x=>x===2));
 for(let i=0;i<2*n;i++)for(let j=0;j<2*n;j++){const parity=cols[i].reduce((s,x,k)=>s+anti(x,cols[j][k]),0)%2;assert.equal(parity,i%n===j%n&&i!==j?1:0);}
 const cnot=operations.filter(x=>x.type==='rotation').length;assert.equal(cnot,(complete?1.5:2)*(n-1));return{n,root,cnot,groups,operations};
}
let seed=0x91fe438;const rand=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)/4294967296;};
const checks=[];for(const n of[1,3,5,7,9,15,21,31])for(let k=0;k<10;k++){const edges=Array.from({length:n-1},(_,j)=>[j+1,Math.floor(rand()*(j+1))]),root=Math.floor(rand()*n),r=construct(n,edges,root);checks.push({n,root,cnot:r.cnot});}
const completeChecks=[];for(const n of[1,3,5,7,9,15,21,31]){const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);const r=construct(n,edges,0,true);completeChecks.push({n,cnot:r.cnot});}
const bfsChecks=[];for(const n of[3,5,7]){const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);const r=solve(n,edges,0);assert.equal(r.minimumCnot,3*(n-1)/2);bfsChecks.push({graph:'complete',n,cnot:r.minimumCnot,visited:r.visited});}
let potentialChecks=0;
for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let p=1;p<4;p++)for(let q=1;q<4;q++){
 const x=canon[a].slice(),z=canon[b].slice();for(let k=0;k<2;k++)if(anti(x[k],p)!==anti(z[k],q)){x[k]^=p;z[k]^=q;}
 const c=kind(...x),d=kind(...z),dk=Number(c>0)+Number(d>0)-Number(a>0)-Number(b>0),da=Number(c===4)+Number(d===4)-Number(a===4)-Number(b===4);
 assert(dk<=1);assert(da<=2);assert(da!==2||dk<=0);potentialChecks++;
}
const result={status:'PASS',scope:'General theorems are proved analytically; finite BFS, local transition checks, and complete Pauli-generator construction checks detect implementation errors.',treeConstructions:checks.length,completeConstructions:completeChecks.length,potentialChecks,checks,completeChecks,bfsChecks,gadgets,exampleTree:construct(7,[[0,1],[0,2],[0,3],[1,4],[2,5],[4,6]],6)};
fs.writeFileSync(path.join(__dirname,'pauli_spreading_graphs_certificate.json'),JSON.stringify(result,null,2));console.log(JSON.stringify({...result,checks:undefined,gadgets:undefined,exampleTree:undefined},null,2));
module.exports={construct,peel};

