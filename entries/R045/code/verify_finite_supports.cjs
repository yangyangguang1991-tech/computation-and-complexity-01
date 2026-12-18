"use strict";
// Independent obstruction test for the squarefree (2,2,2) case. No choice
// of a distinguished cycle, no use of the triangular ordering argument.
const assert=require("node:assert/strict");
function sat(clauses,A) {
  let width=Infinity,chosen=0;
  for(const c of clauses){
    let open=0,last=0;
    for(const lit of c){
      const a=A[Math.abs(lit)];
      if(a===Math.sign(lit)){open=-1;break}
      if(!a){open++;last=lit}
    }
    if(!open)return false;
    if(open>0&&open<width){width=open;chosen=last;if(width===1)break}
  }
  if(!chosen)return true;
  for(const sign of [1,-1]){
    const B=A.slice();
    B[Math.abs(chosen)]=sign*Math.sign(chosen);
    if(sat(clauses,B))return true;
    if(width===1)break
  }
  return false
}
function search(enforceIndependent){
  const D=[],block=[3,12,48];
  let checked=0,immediate=0,survived=0,example=null;
  function solve(){
    checked++;
    const clauses=[],id=new Map();
    // S describes all axes that change. A missing station is frozen.
    for(let S=1;S<=63;S++)for(let cut=-1;cut<3;cut++){
      // cut=-1 forbids a collision. A cut station with exactly one
      // changed axis forbids a reciprocal dependence with the remaining sites.
      if(cut>=0){
        const part=S&block[cut];
        if(!part||part===block[cut]||!(D[31-Math.clz32(part)]&S))continue
      }
      let skip=false,cl=[];
      for(let i=0;i<3;i++){
        const want=S&block[i];
        if(i===cut||!want)continue;
        const a=D[2*i],b=D[2*i+1],T=S&(a|b);
        const active=(Number(!!(T&a))+2*Number(!!(T&b)))<<(2*i);
        if(want&~active){skip=true;break}
        if(active!==block[i])continue;
        // Boolean true = both can change together. If false, each can
        // change alone. Dropping other allowed responses relaxes the test.
        const key=T*3+i;
        if(!id.has(key)){
          id.set(key,id.size+1);
          if(enforceIndependent&&!(a&b))clauses.push([id.get(key)])
        }
        cl.push(want===block[i]?-id.get(key):id.get(key))
      }
      if(!skip){
        if(!cl.length){immediate++;return}
        clauses.push(cl)
      }
    }
    if(sat(clauses,new Int8Array(id.size+1))){
      survived++;if(!example)example=D.slice()
    }
  }
  function extend(j){
    if(j===6){solve();return}
    outer:for(let T=1;T<=63;T++){
      if(T&block[j>>1])continue;
      for(let k=0;k<j;k++)if((T&(1<<k))&&(D[k]&(1<<j)))continue outer;
      D.push(T);extend(j+1);D.pop()
    }
  }
  extend(0);
  return {checked,immediate,survived,example}
}
let main=search(true),relaxation=search(false);
assert(main.checked>0&&main.survived===0&&relaxation.survived>0);
assert(!sat([[1,2],[-1,2],[1,-2],[-2,-1]],new Int8Array(3)));
assert(sat([[1,2],[-1,2],[1,-2]],new Int8Array(3)));
console.log(JSON.stringify({unfiltered:15**6,main,relaxation}));
