'use strict';
// Independent maximum-clique decision search and direct physical witness checks.
const assert = require('node:assert/strict');
const range = n => Array.from({length:n}, (_,i) => i);
const pop = x => { let t=0; for (; x; x &= x-1) t++; return t; };
// Each entry is 0 (Z), 1 (X), or 2 (paired). A paired template is duplicated.
function templates(common) {
  const list=[];
  for (let code=0; code<729; code++) {
    let u=code;
    const a=range(6).map(() => { const v=u%3; u=Math.floor(u/3); return v; });
    const star=a.indexOf(2);
    if (!a.includes(0) || !a.includes(1)) continue;
    if (star!==a.lastIndexOf(2) || (common && star>=0 && star!==5)) continue;
    list.push({a,pair:star>=0});
  }
  return list;
}
function compatible(u,v) {
  let xx=false,xz=false,zx=false;
  for (let c=0;c<6;c++) {
    const a=u.a[c], b=v.a[c];
    xx ||= a===1 && b===1; xz ||= a===1 && b===0; zx ||= a===0 && b===1;
  }
  return xx && xz && zx;
}
function noLargerClique(common, budget, target) {
  const vertices=templates(common);
  const neighbors=vertices.map(u => vertices.map(v => compatible(u,v)));
  const all=range(vertices.length);
  const degree=neighbors.map(row => row.filter(Boolean).length);
  all.sort((i,j) => degree[j]-degree[i]);
  let nodes=0;
  // Disjoint independent color classes of the candidate graph bound clique
  // weight. At most one vertex comes from each class. A paired entry adds 1.
  function visit(candidates, costLeft, want) {
    nodes++;
    if (want<=0) return true;
    const classes=[];
    for (const v of candidates) {
      if (costLeft===0 && vertices[v].pair) continue;
      let c=0;
      while (c<classes.length && classes[c].some(w => neighbors[v][w])) c++;
      (classes[c] ||= []).push(v);
    }
    const order=[], bounds=[];
    let extras=0;
    for (const [c,group] of classes.entries()) {
      if(group.some(v => vertices[v].pair)) extras++;
      for(const v of group){ order.push(v); bounds.push(c+1+Math.min(costLeft,extras)); }
    }
    while(order.length) {
      if(bounds.pop()<want) return false;
      const v=order.pop(), paired=Number(vertices[v].pair);
      const next=order.filter(w => neighbors[v][w]);
      if(visit(next,costLeft-paired,want-1-paired))return true;
    }
    return false;
  }
  assert.equal(visit(all,budget,target),false);
  return {budget,target,nodes};
}
// Read out every requested single-site and two-site word directly.
function colexPlan(m) {
  const edges=range(32).filter(mask => pop(mask)===2).slice(0,m);
  const groups=edges.map(e => 31^e);
  const singles=range(64).filter(s => pop(s)===4 && groups.every(u => (s&u)!==u));
  const labels=groups.flatMap(u=>[u,u]).concat(singles);
  const settings=range(6).map(c=>labels.map((u,i)=>c===5 && i<2*m ? ['B',i^1] : (u&(1<<c)?'X':'Z')));
  const sites=labels.length;
  for(let i=0;i<sites;i++){
    for(const a of ['X','Z'])assert.ok(settings.some(row=>row[i]===a));
    for(let j=i+1;j<sites;j++)for(const [a,b] of [['X','X'],['X','Z'],['Z','X']])
      assert.ok(settings.some(row=>(row[i]===a&&row[j]===b)||
        (a!==b && Array.isArray(row[i])&&row[i][1]===j&&Array.isArray(row[j])&&row[j][1]===i)));
  }
  return {pairs:m,sites,groups,singles};
}
// Can each vertex of a residual clique fix the internal coordinates to a
// distinct set at one rank? Different ranks are tested independently.
function cliqueRepairs(s,h) {
  const factors=s===3?[[[0,1]],[[1,2]],[[0,2]]]:
    [[[0,1],[2,3]],[[0,2],[1,3]],[[0,3],[1,2]]];
  const free=Array(s).fill(0);
  let colors=0;
  for(const [j,edges] of factors.entries()){
    const first=colors++;
    for(const [i,[u,v]] of edges.entries()){
      const c=i>0&&j<h?colors++:first;
      free[u]|=1<<c;free[v]|=1<<c;
    }
  }
  const all=range(1<<colors);
  let product=0;
  for(const base of all){
    let ok=false;
    for(let rank=0;rank<=colors&&!ok;rank++){
      const choices=free.map(f=>all.filter(w=>pop(w)===rank && !((w^base)&~f)));
      function distinct(i,assigned) {
        return i===s || choices[i].some(w=>!assigned.includes(w)&&distinct(i+1,assigned.concat(w)));
      }
      ok=distinct(0,[]);
    }
    product+=Number(ok);
  }
  assert.equal(product,s===4&&h===0?0:all.length);
  return {size:s,splitFactors:h,patterns:all.length,product};
}
const witnesses=range(11).map(colexPlan);
const capacities=witnesses.map((_,m)=>Math.max(...witnesses.slice(0,m+1).map(w=>w.sites)));
assert.deepEqual(capacities,[15,15,15,15,15,16,17,17,18,19,20]);
const repairs=[cliqueRepairs(3,0),...range(4).map(h=>cliqueRepairs(4,h))];
// Each check is only needed at the highest budget on a plateau.
const proofs=[4,5,7,8,9,10].map(m=>noLargerClique(false,m,capacities[m]+1));
console.log(JSON.stringify({status:'PASS',capacities,witnesses,repairs,proofs},null,2));
