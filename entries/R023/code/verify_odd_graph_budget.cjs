'use strict';
// Exhaustive induced-matching extremum in KG(2d+1,d), independent of the
// exterior projection and of the physical reduction. The largest local
// graph below has only 30 vertices and uses exact 32-bit bit masks.
const assert = require('node:assert/strict');
function pop(x){let n=0;for(;x;x&=x-1)n++;return n;}
function family(q,d){return Array.from({length:1<<q},(_,i)=>i).filter(x=>pop(x)===d);}

function search(d) {
  const vertices=family(2*d+1,d);
  const anchor=vertices[0], partner=vertices.find(v=>!(v&anchor));
  const edgeCount=vertices.reduce((sum,u)=>sum+vertices.filter(v=>!(u&v)).length,0)/2;
  const exact=[], counts=Array.from({length:vertices.length+1},()=>[]);
  function anchored(fixed) {
    const rest=vertices.filter(u=>!fixed.includes(u)&&fixed.every(v=>u&v));
    assert.ok(rest.length<=30);
    const adj=rest.map(u=>rest.reduce((mask,v,j)=>u&v?mask:mask|(1<<j),0));
    const independent=fixed.length===1;
    let visited=0;
    function visit(pool,selected,paired,n,e) {
      visited++;
      exact[e]=Math.max(exact[e]||0,n);
      const row=counts[n];
      row[e]=(row[e]||0)+1;
      while(pool){
        const bit=pool&-pool;
        pool^=bit;
        const i=31-Math.clz32(bit), hits=adj[i]&selected;
        if(hits && (independent || hits&(hits-1) || hits&paired))continue;
        const unusable=hits ? adj[i]|adj[31-Math.clz32(hits)] : 0;
        visit(pool&~unusable,selected|bit,hits?paired|hits|bit:paired,n+1,e+Number(!!hits));
      }
    }
    visit((1<<rest.length)-1,0,0,fixed.length,independent?0:1);
    return visited;
  }
  // Relabel any nonempty independent family to contain one fixed vertex,
  // and any other allowed family to contain one fixed unordered disjoint pair.
  const singleVisits=anchored([anchor]), pairVisits=anchored([anchor,partner]);
  let total=1;
  for(let n=1;n<counts.length;n++) for(let e=0;e<counts[n].length;e++){
    if(!counts[n][e])continue;
    const multiplicity=e?counts[n][e]*edgeCount/e:counts[n][e]*vertices.length/n;
    assert.ok(Number.isSafeInteger(multiplicity));
    total+=multiplicity;
  }
  const capacity=exact.map((_,m)=>Math.max(...exact.slice(0,m+1)));
  return {ground:2*d+1,uniformity:d,vertices:vertices.length,graphEdges:edgeCount,
    rootedIndependent:singleVisits,rootedAtDisjointPair:pairVisits,allFeasibleFamilies:total,
    exactPairs:exact,atMostPairs:capacity};
}
const results=[1,2,3].map(search);
assert.deepEqual(results[1].atMostPairs,[4,4,5,6]);
assert.deepEqual(results[2].atMostPairs,[15,15,15,15,15,16,17,17,18,19,20]);
console.log(JSON.stringify({status:'PASS',results},null,2));
