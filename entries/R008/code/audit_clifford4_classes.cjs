// Independent orbit audit by direct enumeration of all 6^4 * 24 output actions.
// Does not reuse the classification program's H/S/SWAP orbit traversal.
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict'),crypto=require('node:crypto');
let input=path.join(__dirname,'clifford4_maxima_classification.json');if(!fs.existsSync(input))input=path.join(__dirname,'../work/clifford4_maxima_classification.json');
const raw=fs.readFileSync(input,'utf8'),r=JSON.parse(raw),letters='IXZY';
const multiplyTable={II:'I',IX:'X',IY:'Y',IZ:'Z',XI:'X',XX:'I',XY:'Z',XZ:'Y',YI:'Y',YX:'Z',YY:'I',YZ:'X',ZI:'Z',ZX:'Y',ZY:'X',ZZ:'I'};
function multiply(a,b){return [...a].map((c,j)=>multiplyTable[c+b[j]]).join('');}
function anticommute(a,b){return [...a].filter((c,j)=>c!=='I'&&b[j]!=='I'&&c!==b[j]).length%2;}
function name(v){let s='';for(let j=0;j<4;j++)s+=letters[(Math.floor(v/2**j)%2)+2*(Math.floor(v/2**(4+j))%2)];return s;}
const labels=Array.from({length:256},(_,v)=>name(v));
const planes=[];for(let a=1;a<256;a++)for(let b=a+1;b<256;b++)if(b<(a^b)&&anticommute(labels[a],labels[b]))planes.push([labels[a],labels[b],multiply(labels[a],labels[b])]);
assert.equal(planes.length,5440);
function decode(k){const ids=[];for(let j=0;j<4;j++){const d=k%5440;ids.unshift(d);k=(k-d)/5440;}assert.equal(k,0);return ids.map(i=>planes[i]);}
function canon(ps){return ps.map(p=>p.slice().sort().join(',')).sort().join('|');}
function permutations(a){if(!a.length)return [[]];return a.flatMap((x,j)=>permutations(a.filter((_,k)=>j!==k)).map(rest=>[x,...rest]));}
const axes=permutations(['X','Y','Z']),wires=permutations([0,1,2,3]);
const targetCanonical=new Set(),summaries=[];
let scoreChecks=0,orthogonalityChecks=0,directGroupActions=0;
for(const orbit of r.orbits){
 const expected=new Set(orbit.keys.map(k=>canon(decode(k))));assert.equal(expected.size,orbit.size);
 for(const k of orbit.keys){
  const ps=decode(k);assert.equal(new Set(ps.flat()).size,12);
  for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(const x of ps[a])for(const y of ps[b]){assert.equal(anticommute(x,y),0);orthogonalityChecks++;}
  let images=['IIII'];for(const p of ps)images=images.flatMap(x=>p.map(y=>multiply(x,y)));assert.equal(new Set(images).size,81);
  assert.equal(images.reduce((s,p)=>s+3**([...p].filter(c=>c==='I').length),0),449);scoreChecks++;
  const c=canon(ps);assert(!targetCanonical.has(c));targetCanonical.add(c);
 }
 const base=decode(orbit.keys[0]),actual=new Set();
 for(let a=0;a<1296;a++){
  let t=a;const axisMaps=[];for(let j=0;j<4;j++){axisMaps.push(axes[t%6]);t=Math.floor(t/6);}
  const mapped=base.map(p=>p.map(s=>[...s].map((c,j)=>c==='I'?'I':axisMaps[j]['XYZ'.indexOf(c)]).join('')));
  for(const perm of wires){actual.add(canon(mapped.map(p=>p.map(s=>perm.map(j=>s[j]).join('')))));directGroupActions++;}
 }
 assert.equal(actual.size,expected.size);for(const s of expected)assert(actual.has(s));
 summaries.push({containsDualAxis:orbit.containsDualAxis,orbitSize:actual.size,directActions:1296*24,quotientMinimumChainCnot:orbit.minChainCnot,quotientMaximumChainCnot:orbit.maxChainCnot});
}
assert.equal(targetCanonical.size,4536);assert.equal(scoreChecks,4536);assert.equal(r.totalStates,1523200);
assert.deepEqual(summaries.map(s=>s.orbitSize).sort((a,b)=>a-b),[648,3888]);
function rank(matrix){matrix=matrix.map(r=>r.slice());let k=0;for(let j=0;j<matrix[0].length;j++){let i=k;while(i<matrix.length&&!matrix[i][j])i++;if(i===matrix.length)continue;[matrix[k],matrix[i]]=[matrix[i],matrix[k]];for(let t=0;t<matrix.length;t++)if(t!==k&&matrix[t][j])for(let u=j;u<matrix[0].length;u++)matrix[t][u]^=matrix[k][u];k++;}return k;}
function action(s,word){for(const p of word)if(anticommute(s,p))s=multiply(s,p);return s;}
const inputGenerators=Array.from({length:4},(_,j)=>['I'.repeat(j)+'X'+'I'.repeat(3-j),'I'.repeat(j)+'Z'+'I'.repeat(3-j)]).flat();
const xy=c=>c==='X'||c==='Y'?1:0,zy=c=>c==='Z'||c==='Y'?1:0;
function matrixFor(word){const gs=inputGenerators.map(s=>action(s,word));return Array.from({length:8},(_,i)=>gs.map(s=>(i%2?zy:xy)(s[Math.floor(i/2)])));}
function blocks(M){return Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>rank([M[2*i].slice(2*j,2*j+2),M[2*i+1].slice(2*j,2*j+2)])));}
const directWitnesses=[['IYYI','YZII','IIXY','IYYI','ZXII','IIZZ','IYYI'],JSON.parse(fs.readFileSync(path.join(__dirname,'clifford4_bfs_chain.json'),'utf8')).word];
const ideal=matrixFor(['ZZZZ','XXXX']);const reversed=ideal.map(row=>[...row.slice(6,8),...row.slice(4,6),...row.slice(2,4),...row.slice(0,2)]);
const expectedRankPattern=[[2,2,2,1],[2,2,1,2],[2,1,2,2],[1,2,2,2]];
assert.deepEqual(blocks(reversed),expectedRankPattern);assert.equal(rank(reversed.slice(4).map(row=>row.slice(0,4))),4);
const inequivalenceWitnesses=directWitnesses.map(word=>{const M=matrixFor(word),ranks=blocks(M),cross=M.slice(4).map(row=>row.slice(0,4));assert.deepEqual(ranks,expectedRankPattern);assert.equal(rank(cross),3);return{word,blockRankPattern:ranks,middleCutCrossBlock:cross,middleCutRank:3};});
const result={status:'PASS',scope:'Independent direct output-group enumeration and exact score verification of every reported maximizing state. Completeness outside the 4536 maximizers depends on the separately reviewed full-space BFS.',classificationSha256:crypto.createHash('sha256').update(raw).digest('hex'),directGroupActions,scoreChecks,orthogonalityChecks,orbits:summaries,inequivalence:{witnesses:inequivalenceWitnesses,dualAxisWithInputReversal:{blockRankPattern:blocks(reversed),middleCutCrossBlock:reversed.slice(4).map(row=>row.slice(0,4)),middleCutRank:4},argument:'The dual-axis map commutes with every wire permutation. Any independent input/output permutations reduce to one net permutation after relabeling local frames. Its rank-one block positions force this permutation to be reversal. Block-diagonal local frames preserve the rank across the fixed middle cut, contradicting 3 versus 4.'},limit:'Chain distances refer to states already quotiented by input local Cliffords and input wire permutations; do not claim every fixed physical unitary in an orbit has this exact synthesis cost.'};
fs.writeFileSync(path.join(__dirname,'clifford4_classes_independent_audit.json'),JSON.stringify(result,null,2));console.log(JSON.stringify(result,null,2));
