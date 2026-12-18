/* Independent support enumeration by exact stationary-flow equations.
 * Node.js 18+. Recompute supports and deadlines before comparing with the
 * circulation certificate. No geometric cycle-mixture enumeration is used.
 */
'use strict';
const fs=require('node:fs');
const path=require('node:path');
const assert=require('node:assert/strict');
const ids=n=>Array.from({length:n},(_,i)=>i);
function bits(mask,n) { return ids(n).filter(k=>(mask>>>k)&1); }
function smallCycles() {
  const bad=new Set();
  for(let n=1;n<=4;n++) for(let j=0;j<3**n;j++) {
    const w=ids(n).map(i=>Math.floor(j/3**i)%3);
    if(new Set(w).size===3) continue;
    const histories=w.map((a,i)=>3*a+w[(i+1)%n]);
    if(new Set(histories).size!==n) continue;
    let mask=0;
    histories.forEach((h,i)=>{mask|=1<<(3*h+w[(i+2)%n]);});
    bad.add(mask);
  }
  return [...bad];
}
const gcd=(a,b)=>b===0?Math.abs(a):gcd(b,a%b);
let biggestIntermediate=0;
function positiveUnique(mask) {
  const edges=bits(mask,27), m=edges.length;
  const a=ids(12).map((_,i)=>Array(m).fill(0).concat(i<9?0:1));
  edges.forEach((e,k)=>{
    const u=Math.floor(e/3), v=e%9;
    a[u][k]++; a[v][k]--;
    a[9+u%3][k]=1;
  });
  for(let k=0;k<m;k++) {
    const j=a.findIndex((r,i)=>i>=k && r[k]!==0);
    if(j<0) return false;
    [a[k],a[j]]=[a[j],a[k]];
    for(let i=0;i<12;i++) if(i!==k && a[i][k]!==0) {
      const d=gcd(a[k][k],a[i][k]), x=a[k][k]/d, y=a[i][k]/d;
      for(let s=0;s<=m;s++) {
        const v=x*a[i][s], w=y*a[k][s];
        assert(Number.isSafeInteger(v) && Number.isSafeInteger(w) && Number.isSafeInteger(v-w));
        biggestIntermediate=Math.max(biggestIntermediate,Math.abs(v),Math.abs(w),Math.abs(v-w));
        a[i][s]=v-w;
      }
      const g=a[i].reduce(gcd,0);
      if(g>1) for(let s=0;s<=m;s++) a[i][s]/=g;
    }
  }
  for(let i=m;i<12;i++) if(a[i][m]!==0) return false;
  return ids(m).every(i=>Math.sign(a[i][m])===Math.sign(a[i][i]));
}
function supports() {
  const forbidden=smallCycles(), found=[];
  assert.equal(forbidden.length,15);
  let systems=0;
  for(let vertices=1;vertices<512;vertices++) {
    const active=bits(vertices,9);
    if(new Set(active.map(j=>j%3)).size!==3) continue;
    const choices=active.map(v=>{
      const rows=[];
      for(let s=1;s<8;s++) {
        const z=bits(s,3);
        const head=z.reduce((n,x)=>n|(1<<((3*v+x)%9)),0);
        if((head&vertices)===head && !(head&(1<<v))) rows.push([s<<(3*v),head,z.length]);
      }
      return rows;
    });
    function visit(j,mask,incoming,size) {
      if(size+active.length-j>11) return;
      if(j===active.length) {
        if(incoming!==vertices || forbidden.some(f=>(mask&f)===f)) return;
        systems++;
        if(positiveUnique(mask)) found.push(mask);
        return;
      }
      for(const [edges,head,n] of choices[j]) visit(j+1,mask|edges,incoming|head,size+n);
    }
    visit(0,0,0,0);
  }
  return {systems,found:found.sort((a,b)=>a-b)};
}
function canonical(mask) {
  let best=Infinity;
  for(let i=0;i<3;i++) for(let j=0;j<3;j++) if(i!==j) {
    const perm=[i,j,3-i-j];
    const v=bits(mask,27).reduce((m,e)=>m|(1<<(9*perm[Math.floor(e/9)]
        +3*perm[Math.floor(e/3)%3]+perm[e%3])),0);
    best=Math.min(v,best);
  }
  return best;
}
function horizon(a,b) {
  const out=m=>ids(9).map(i=>bits((m>>>(3*i))&7,3).map(z=>(3*i+z)%9));
  const x=out(a),y=out(b);
  const alive=ids(81).filter(u=>x[Math.floor(u/9)].length && y[u%9].length);
  const next=ids(81).map(u=>x[Math.floor(u/9)].flatMap(v=>y[u%9].map(w=>9*v+w)));
  let worst=0;
  for(let target=0;target<9;target++) {
    let current=new Set(alive);
    for(let n=1;n<=82;n++) {
      const descend=new Set();
      for(const u of current) {
        const letter=3*(Math.floor(u/9)%3)+u%3;
        if(letter!==target && next[u].some(v=>current.has(v))) descend.add(u);
      }
      if(descend.size===0) {worst=Math.max(worst,n);break;}
      if(descend.size===current.size) return null;
      current=descend;
      assert(n<82);
    }
  }
  return worst;
}
function coloring(edges,k,n) {
  const adj=ids(n).map(()=>[]);
  for(const [i,j] of edges) {adj[i].push(j);adj[j].push(i);}
  const color=Array(n).fill(-1);
  function extend() {
    let pick=-1,score=-1;
    for(const i of ids(n)) if(color[i]<0) {
      const value=n*new Set(adj[i].map(j=>color[j]).filter(c=>c>=0)).size+adj[i].length;
      if(value>score){pick=i;score=value;}
    }
    if(pick<0) return true;
    for(let t=0;t<k;t++) if(adj[pick].every(j=>color[j]!==t)) {
      color[pick]=t;
      if(extend()) return true;
      color[pick]=-1;
    }
    return false;
  }
  return extend()?color:null;
}
const {systems,found}=supports();
const reps=[...new Set(found.map(canonical))].sort((a,b)=>a-b), finite=[];
for(let i=0;i<reps.length;i++) for(let j=i;j<reps.length;j++) {
  const d=horizon(reps[i],reps[j]);
  if(d!==null) finite.push([i,j,d]);
}
const short=finite.filter(e=>e[2]<30), c2=coloring(short,2,reps.length), c3=coloring(finite,3,reps.length);
assert(c2 && c3 && Math.min(...finite.map(e=>e[2]))===15);
const tri=[];
for(let i=0;i<reps.length;i++) for(let j=i+1;j<reps.length;j++) for(let k=j+1;k<reps.length;k++) {
  const selected=finite.filter(([a,b])=>[i,j,k].includes(a) && [i,j,k].includes(b));
  if(selected.length===3) tri.push(Math.max(...selected.map(e=>e[2])));
}
assert.equal(Math.min(...tri),30);
const original=JSON.parse(fs.readFileSync(path.join(__dirname,'graphical_deadlines.json'),'utf8').replace(/^\uFEFF/,''));
const hex=m=>m.toString(16).padStart(7,'0');
assert.deepEqual(found.map(hex),original.minimal_supports);
assert.deepEqual(reps.map(hex),original.representatives);
assert.deepEqual(finite,original.finite_edges);
console.log(JSON.stringify({independent_linear_systems:systems,largest_integer_intermediate:biggestIntermediate,
  positive_unique_supports:found.length,independent_orbits:reps.length,
  pairs_checked:reps.length*(reps.length+1)/2,finite_pairs:finite.length,
  finite_triangles:tri.length,minimum_triangle_deadline:Math.min(...tri),
  two_colors_before_thirty:c2,three_colors_all_deadlines:c3},null,2));
