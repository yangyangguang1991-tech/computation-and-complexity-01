'use strict';
// Independent oracle: multiply sparse Pauli operators in Z[zeta_8].
// Does not use compiler phase tables, path recursion, Gram reduction or isometry solver.
const fs=require('node:fs'),path=require('node:path');
const {compileFourT,imageOfPauli}=require('./compile_four_t.cjs');
const assert=(b,m)=>{if(!b)throw Error(m);};
const z=()=>[0n,0n,0n,0n],one=()=>[1n,0n,0n,0n];
const plus=(a,b)=>a.map((x,i)=>x+b[i]),times=(a,b)=>{const c=z();for(let i=0;i<4;i++)for(let j=0;j<4;j++)c[(i+j)%4]+=a[i]*b[j]*(i+j>=4?-1n:1n);return c;};
const conj=a=>[a[0],-a[3],-a[2],-a[1]],zero=a=>a.every(x=>x===0n),neg=a=>a.map(v=>-v);
function unitPower(k){k=(k%8+8)%8;const a=z();a[k%4]=k>=4?-1n:1n;return a;}
function count(v){let c=0;while(v){v&=v-1n;c++;}return c;}
const coordinatesCache=new Map();
function packed(p){if(coordinatesCache.has(p))return coordinatesCache.get(p);let a=p,x=0n,z=0n,pos=1n;while(a){if(a&1n)x|=pos;if(a&2n)z|=pos;pos<<=1n;a>>=2n;}const result={x,z,y:count(x&z)};coordinatesCache.set(p,result);return result;}
function phase(p,q){const a=packed(p),b=packed(q);return((a.y+b.y+2*count(a.z&b.x)-count((a.x^b.x)&(a.z^b.z)))%4+4)%4;}
function multiply(A,B){const C=new Map();for(const[p,a]of A)for(const[q,b]of B){const label=p^q,coefficient=times(times(a,b),unitPower(2*phase(p,q)));C.set(label,plus(C.get(label)||z(),coefficient));}for(const[p,a]of C)if(zero(a))C.delete(p);return C;}
function gate(axis){const sign=axis<0n?-1n:1n,p=axis<0n?-axis:axis,first=[1n,0n,0n,-1n],second=[sign,0n,0n,sign];return p===0n?new Map([[0n,plus(first,second)]]):new Map([[0n,first],[p,second]]);}
function conjugatedColumn(axes,p){let state=new Map([[p,one()]]);for(const axis of axes){const V=gate(axis),Va=new Map([...V].map(([q,a])=>[q,conj(a)]));state=multiply(multiply(V,state),Va);}return{state,denominator:4n**BigInt(axes.length)};}
function readPauli(word,n){let sign=1n;if(word[0]==='-'){sign=-1n;word=word.slice(1);}assert(word.length===n,'oracle input string width');let p=0n,place=1n;for(const char of word){p+=BigInt({I:0,X:1,Z:2,Y:3}[char])*place;place*=4n;}return sign*p;}
let seed=0xb589c23;function random32(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;}
function randomLabel(n){let p=0n;for(let k=0;k<2*n;k+=32)p|=BigInt(random32())<<BigInt(k);return p&((1n<<BigInt(2*n))-1n);}
function conjugateSignedPauli(p,axes){let s=p<0n?-1n:1n;p=p<0n?-p:p;for(const a of axes){const ab=phase(a,p),ba=phase(p,a);if(ab!==ba){s*=((ab+1)%4===0)?1n:-1n;p^=a;}}return s*p;}
function labelString(p,n){const sign=p<0n?'-':'';p=p<0n?-p:p;let result='';for(let j=0;j<n;j++){result+={0:'I',1:'X',2:'Z',3:'Y'}[Number(p%4n)];p/=4n;}return sign+result;}
function words(values,k){if(k===0)return[[]];return words(values,k-1).flatMap(w=>values.map(a=>[...w,a]));}
function verify(){const started=Date.now(),tally={circuits:0,columns:0,probabilityChecks:0,maxTerms:0,maxCliffordQuarterTurns:0,branches:{},byQubitCount:{}},families={};
 function check(n,raw,queries,family){const axes=raw.map(a=>typeof a==='string'&&/[IXZY]/.test(a)?readPauli(a,n):BigInt(a)),r=compileFourT(n,raw);tally.circuits++;families[family]=(families[family]||0)+1;tally.branches[r.branch]=(tally.branches[r.branch]||0)+1;tally.byQubitCount[n]=(tally.byQubitCount[n]||0)+1;tally.maxTerms=Math.max(tally.maxTerms,r.mixture.length);
  const total=r.mixture.reduce((s,t)=>[s[0]+BigInt(t.weight[0]),s[1]+BigInt(t.weight[1])],[0n,0n]);assert(total[0]===16n&&total[1]===0n,'normalized compiler output');for(const term of r.mixture){assert(term.transvectionAxes.length<=12,'quarter-turn construction bound');tally.maxCliffordQuarterTurns=Math.max(tally.maxCliffordQuarterTurns,term.transvectionAxes.length);}
  for(const input of queries){tally.columns++;const exact=conjugatedColumn(axes,input),mixed=new Map();for(let j=0;j<r.mixture.length;j++){const q=imageOfPauli(r,j,input),v=mixed.get(q)||[0n,0n],w=r.mixture[j].weight.map(BigInt);mixed.set(q,[v[0]+w[0],v[1]+w[1]]);}
   const union=new Set([...exact.state.keys(),...mixed.keys()]);for(const q of union){const coefficient=exact.state.get(q)||z();assert(coefficient[2]===0n&&coefficient[3]===-coefficient[1],'Hermitian transfer coefficient');const sq=times(coefficient,coefficient),weight=mixed.get(q)||[0n,0n],den=exact.denominator**2n;assert(sq[2]===0n&&sq[3]===-sq[1],'real probability coefficient');assert(sq[0]*16n===weight[0]*den&&sq[1]*16n===weight[1]*den,'probability mismatch: '+JSON.stringify({n,axes:axes.map(String),input:String(input),output:String(q),branch:r.branch}));tally.probabilityChecks++;}}
  return r;
 }
 for(let k=0;k<=4;k++)for(const a of words([1n,2n,3n,-1n,-2n,-3n],k))check(1,a,[0n,1n,2n,3n],'all_signed_one_qubit_words');
 for(let k=0;k<=4;k++)for(const a of words([2n,8n,10n,-2n,-8n,-10n],k))check(2,a,Array.from({length:16},(_,i)=>BigInt(i)),'all_signed_commuting_rank_two_words');
 const representatives=JSON.parse(fs.readFileSync(path.join(__dirname,'four_t_exact_certificate.json'),'utf8')).reports;
 for(const r of representatives){check(r.n,r.axes.map(BigInt),Array.from({length:4**r.n},(_,i)=>BigInt(i)),'all_canonical_certificate_columns');for(const n of[4,8,32,100]){const conjugator=Array.from({length:6},()=>randomLabel(n)||1n),axes=r.axes.map(a=>conjugateSignedPauli(BigInt(a),conjugator)*(random32()&1?-1n:1n)),queries=[0n,...axes.map(a=>a<0n?-a:a),randomLabel(n),randomLabel(n),randomLabel(n)];check(n,axes,queries,'large_register_conjugates_and_signs');}}
 for(const n of[2,3,4,8,32,100])for(let k=0;k<48;k++){const axes=Array.from({length:4},()=>{const p=randomLabel(n)||1n;return random32()&1?-p:p;});check(n,axes,Array.from({length:12},()=>randomLabel(n)),'random_four_axes');}
 for(const n of[1,2,8,100]){const axes=[0n,randomLabel(n)||1n,0n,-(randomLabel(n)||1n)];check(n,axes.map(a=>labelString(a,n)),[0n,...Array.from({length:7},()=>randomLabel(n))],'string_parser_and_identity_axes');}
 const sharp=check(4,['ZIII','IZII','IIZI','IIIZ'],[readPauli('XXXX',4)],'sharp_sixteen_term_example'),sharpColumn=conjugatedColumn([2n,8n,32n,128n],85n);assert(sharp.mixture.length===16&&sharpColumn.state.size===16,'sixteen-term lower-bound example');
 const demo=JSON.parse(fs.readFileSync(path.join(__dirname,'four_t_100_qubit_input.json'),'utf8')),demoWords=['I'.repeat(100),'X'.repeat(100),'Z'.repeat(100),'Y'.repeat(100),'X'+'I'.repeat(99),'Z'+'I'.repeat(99),'IX'+'I'.repeat(98),'XZ'+'I'.repeat(98),'XY'+'I'.repeat(98)],demoAxes=demo.axes.map(w=>readPauli(w,demo.n));check(demo.n,demo.axes,[...demoWords.map(w=>readPauli(w,demo.n)),...Array.from({length:15},()=>randomLabel(demo.n))],'delivered_100_qubit_example');
 const demoColumns=demoWords.map(input=>{const v=conjugatedColumn(demoAxes,readPauli(input,demo.n)),den=v.denominator**2n;return{input,probabilities:[...v.state].map(([p,c])=>{const a=times(c,c);assert((16n*a[0])%den===0n&&(16n*a[1])%den===0n,'demo coefficient denominator');return{output:String(p),weight:[16n*a[0]/den,16n*a[1]/den].map(String)};}).sort((a,b)=>BigInt(a.output)<BigInt(b.output)?-1:1)};});
 const invalid=[{n:0,axes:[]},{n:2,axes:[1,2,3,4,5]},{n:2,axes:['XYZ']},{n:2,axes:['16']},{n:2,axes:[Number.MAX_SAFE_INTEGER+1]}];let rejected=0;for(const t of invalid){let error=false;try{compileFourT(t.n,t.axes);}catch{error=true;}assert(error,'invalid input was accepted');rejected++;}
 return{status:'PASS',oracle:'Independent sparse Pauli operator multiplication over Z[zeta_8], generic V P V-adjoint product, no floating point',seed:'0x0b589c23',...tally,families,invalidInputsRejected:rejected,sharpSupportExample:{n:4,axes:['ZIII','IZII','IIZI','IIIZ'],input:'XXXX',positiveOutputs:16,eachProbability:'1/16',necessaryMixtureTerms:16},demoColumns,elapsedMilliseconds:Date.now()-started,scope:'The all-n proof is analytic. These exact implementation checks cover all signed one-qubit words through length four, all signed commuting rank-two words through length four, every column of all 176 canonical representatives, and sampled large-register conjugates up to 100 qubits.'};
}
if(require.main===module){const r=verify();fs.writeFileSync(path.join(__dirname,'four_t_compiler_checks.json'),JSON.stringify(r,null,2));console.log(JSON.stringify({...r,demoColumns:'Nine exact oracle columns stored in JSON'}));}
module.exports={verify};
