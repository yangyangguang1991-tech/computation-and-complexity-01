// Exhaust all quotient states on the chain, then classify score maximizers
// under OUTPUT local Clifford and arbitrary output permutation. The latter
// quotient is used only for structural classification, never for chain costs.
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const pc=v=>{let c=0;while(v){v&=v-1;c++;}return c;};
const symp=(a,b)=>pc(((a&15)&(b>>>4))^((b&15)&(a>>>4)))%2;
function planeCode(a,b){const r=[a,b,a^b].sort((x,y)=>x-y);return r[0]*256+r[1];}
const planes=[],index=new Int32Array(65536).fill(-1);
for(let a=1;a<256;a++)for(let b=a+1;b<256;b++)if(b<(a^b)&&symp(a,b)){index[a*256+b]=planes.length;planes.push([a,b,a^b]);}
const B=planes.length;assert.equal(B,5440);
function key(a,b,c,d){if(a>b)[a,b]=[b,a];if(c>d)[c,d]=[d,c];if(a>c)[a,c]=[c,a];if(b>d)[b,d]=[d,b];if(b>c)[b,c]=[c,b];return ((a*B+b)*B+c)*B+d;}
function decode(k){const d=k%B;k=(k-d)/B;const c=k%B;k=(k-c)/B;const b=k%B;return [(k-b)/B,b,c,d];}
const gates=[];for(let i=0;i<3;i++)for(let a=1;a<=3;a++)for(let b=1;b<=3;b++)gates.push(((a&1)<<i)|((a>>>1)<<(4+i))|((b&1)<<(i+1))|((b>>>1)<<(5+i)));
function tabulate(actions){const tab=new Uint16Array(actions.length*B);for(let g=0;g<actions.length;g++)for(let p=0;p<B;p++)tab[g*B+p]=index[planeCode(actions[g](planes[p][0]),actions[g](planes[p][1]))];return tab;}
const trans=tabulate(gates.map(p=>v=>symp(v,p)?v^p:v));
const weights=Array.from({length:256},(_,v)=>3**(4-pc((v&15)|(v>>>4))));
function score(ids){const [a,b,c,d]=ids.map(i=>planes[i]);let s=0;for(const x of a)for(const y of b)for(const z of c)for(const w of d)s+=weights[x^y^z^w];return s;}
const start=key(...Array.from({length:4},(_,i)=>index[planeCode(1<<i,1<<(i+4))]));
const MAX=1523200,queue=new Float64Array(MAX),parent=new Uint32Array(MAX),via=new Uint8Array(MAX),dist=new Uint8Array(MAX),seen=new Map([[start,0]]),targets=new Set(),levels=[];
queue[0]=start;let tail=1,last=-1;const started=Date.now();
for(let head=0;head<tail;head++){
 const d=dist[head],ids=decode(queue[head]);
 if(d!==last){if(last>=0)console.log(JSON.stringify({depth:last,...levels[last],seconds:(Date.now()-started)/1000}));last=d;levels[d]={states:0,maxScore:0,targetCount:0};}
 const s=score(ids);levels[d].states++;levels[d].maxScore=Math.max(levels[d].maxScore,s);assert(s<=449);
 if(s===449){targets.add(queue[head]);levels[d].targetCount++;}
 for(let g=0;g<gates.length;g++){const off=g*B,k=key(trans[off+ids[0]],trans[off+ids[1]],trans[off+ids[2]],trans[off+ids[3]]);if(!seen.has(k)){assert(tail<MAX);seen.set(k,tail);queue[tail]=k;parent[tail]=head;via[tail]=g;dist[tail]=d+1;tail++;}}
}
assert.equal(tail,MAX);console.log(JSON.stringify({depth:last,...levels[last],seconds:(Date.now()-started)/1000}));
function name(v){let s='';for(let j=0;j<4;j++)s+='IXZY'[((v>>>j)&1)+2*((v>>>(4+j))&1)];return s;}
function word(k){let i=seen.get(k),a=[];while(i){a.push(name(gates[via[i]]));i=parent[i];}return a.reverse();}
const local=[];for(let j=0;j<4;j++){
 local.push(v=>{const t=((v>>>j)^(v>>>(j+4)))&1;return t?v^(1<<j)^(1<<(j+4)):v;});
 local.push(v=>v^(((v>>>j)&1)<<(j+4)));
}
for(let j=0;j<3;j++)local.push(v=>{for(const off of[0,4]){const t=((v>>>(j+off))^(v>>>(j+1+off)))&1;if(t)v^=(1<<(j+off))|(1<<(j+1+off));}return v;});
const localT=tabulate(local),classified=new Set(),orbits=[];
const ideal=v=>v^(pc(v>>>4)%2?15:0)^(pc(v&15)%2?240:0);
const idealKey=key(...Array.from({length:4},(_,j)=>index[planeCode(ideal(1<<j),ideal(1<<(j+4)))]));assert.equal(score(decode(idealKey)),449);
for(const seed of targets)if(!classified.has(seed)){
 const orbit=[seed];classified.add(seed);let best=seed,maxDistance=0,minDistance=99,hasIdeal=false;
 for(let p=0;p<orbit.length;p++){
  const k=orbit[p],ids=decode(k),d=dist[seen.get(k)];maxDistance=Math.max(maxDistance,d);if(d<minDistance){minDistance=d;best=k;}if(k===idealKey)hasIdeal=true;
  for(let g=0;g<local.length;g++){const o=g*B,t=key(localT[o+ids[0]],localT[o+ids[1]],localT[o+ids[2]],localT[o+ids[3]]);assert(targets.has(t));if(!classified.has(t)){classified.add(t);orbit.push(t);}}
 }
 orbits.push({size:orbit.length,minChainCnot:minDistance,maxChainCnot:maxDistance,containsDualAxis:hasIdeal,bestWord:word(best),bestPlanes:decode(best).map(id=>planes[id].map(name)),keys:orbit});
}
assert.equal(classified.size,targets.size);
const result={status:'PASS',scope:'n=4 ancilla-free Clifford; all chain-reachable quotient states fully scored; output-local/permutation orbits used only for structural classification',totalStates:tail,maxScore:449,totalMaximizingStates:targets.size,levels:levels.map((x,depth)=>({depth,...x})),orbits,elapsedSeconds:(Date.now()-started)/1000};
fs.writeFileSync(path.join(__dirname,'clifford4_maxima_classification.json'),JSON.stringify(result,null,2));console.log(JSON.stringify({...result,orbits:orbits.map(({keys,...r})=>r)},null,2));
