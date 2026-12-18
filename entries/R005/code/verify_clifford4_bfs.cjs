// Exact BFS of orthogonal Pauli-plane decompositions, n=4.
// Quotienting by input local Cliffords and input wire permutations preserves
// both full-support score and left multiplication by each allowed gate.
// Run: node verify_clifford4_bfs.cjs [chain|all]
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const topology=process.argv[2]||'chain',n=4,mask=15;
assert(['chain','all'].includes(topology));
function parity(v){return (0x6996 >>> ((v^(v>>>4))&15))&1;}
function symp(a,b){return parity(((a&15)&(b>>>4))^((b&15)&(a>>>4)));}
function planeCode(a,b){let c=a^b;if(a>b)[a,b]=[b,a];if(b>c)[b,c]=[c,b];if(a>b)[a,b]=[b,a];return a*256+b;}
const planes=[],index=new Int32Array(65536).fill(-1);
for(let a=1;a<256;a++)for(let b=a+1;b<256;b++)if(b<(a^b)&&symp(a,b)){index[a*256+b]=planes.length;planes.push([a,b,a^b]);}
const B=planes.length;assert.equal(B,5440);assert(Number.isSafeInteger(B**4));
const gates=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(topology==='all'||j===i+1)for(let a=1;a<=3;a++)for(let b=1;b<=3;b++)gates.push(((a&1)<<i)|((a>>>1)<<(4+i))|((b&1)<<j)|((b>>>1)<<(4+j)));
const trans=new Uint16Array(gates.length*B);
for(let g=0;g<gates.length;g++)for(let p=0;p<B;p++){const v=planes[p],r=v.slice(0,2).map(x=>symp(x,gates[g])?x^gates[g]:x),id=index[planeCode(...r)];assert(id>=0);trans[g*B+p]=id;}
function key(a,b,c,d){if(a>b)[a,b]=[b,a];if(c>d)[c,d]=[d,c];if(a>c)[a,c]=[c,a];if(b>d)[b,d]=[d,b];if(b>c)[b,c]=[c,b];return ((a*B+b)*B+c)*B+d;}
function decode(k){const d=k%B;k=(k-d)/B;const c=k%B;k=(k-c)/B;const b=k%B;return [(k-b)/B,b,c,d];}
const weights=new Uint8Array(256);for(let v=0;v<256;v++){let b=(v&15)|(v>>>4),w=0;while(b){w+=b&1;b>>>=1;}weights[v]=3**(4-w);}
function score(ids){let s=0;const [a,b,c,d]=ids.map(i=>planes[i]);for(const x of a)for(const y of b)for(const z of c)for(const w of d)s+=weights[x^y^z^w];return s;}
function name(p){let s='';for(let i=0;i<4;i++)s+='IXZY'[((p>>>i)&1)+2*((p>>>(4+i))&1)];return s;}
const start=key(...Array.from({length:4},(_,i)=>index[planeCode(1<<i,1<<(i+4))]));
const MAX=1523200,queue=new Float64Array(MAX),parent=new Uint32Array(MAX),via=new Uint8Array(MAX),dist=new Uint8Array(MAX),seen=new Map([[start,0]]);
queue[0]=start;let tail=1,found=-1,last=-1;const levels=[];const started=Date.now();
for(let head=0;head<tail;head++){
 const d=dist[head],ids=decode(queue[head]);assert.equal(key(...ids),queue[head]);
 if(d!==last){if(last>=0)console.log(JSON.stringify({finishedDepth:last,...levels[last],discovered:tail,elapsedSeconds:(Date.now()-started)/1000}));last=d;levels[d]={states:0,maxScore:0};}
 const s=score(ids);levels[d].states++;levels[d].maxScore=Math.max(s,levels[d].maxScore);
 if(s===449){found=head;break;}
 for(let g=0;g<gates.length;g++){const off=g*B,k=key(trans[off+ids[0]],trans[off+ids[1]],trans[off+ids[2]],trans[off+ids[3]]);if(!seen.has(k)){assert(tail<MAX);seen.set(k,tail);queue[tail]=k;parent[tail]=head;via[tail]=g;dist[tail]=d+1;tail++;}}
}
assert(found>=0);let walk=found;const word=[];while(walk){word.push(gates[via[walk]]);walk=parent[walk];}word.reverse();
// Independently apply the witness to each full-support input vector.
let witnessScore=0;for(let v=0;v<256;v++)if(((v&15)|(v>>>4))===15){let out=v;for(const g of word)if(symp(out,g))out^=g;witnessScore+=weights[out];}assert.equal(witnessScore,449);
const result={status:'PASS',n,topology,gateSet:'CNOT plus arbitrary single-qubit Clifford, no ancillary qubits',minimumCnot:dist[found],targetScore:449,word:word.map(name),wordLabels:word,levels:levels.map((x,d)=>({depth:d,...x,complete:d<dist[found]})),discoveredStates:tail,checkedStates:levels.reduce((s,x)=>s+x.states,0),quotientTotalStates:MAX,planeCount:B,elapsedSeconds:(Date.now()-started)/1000,method:'Exact BFS on unordered orthogonal decompositions into nondegenerate two-dimensional Pauli planes. Each edge is one allowed weight-two pi/4 Pauli rotation.'};
fs.writeFileSync(path.join(__dirname,`clifford4_bfs_${topology}.json`),JSON.stringify(result,null,2));console.log(JSON.stringify(result,null,2));
