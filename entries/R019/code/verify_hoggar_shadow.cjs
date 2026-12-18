/* Self-contained exact verifier for the flagged Hoggar-twin state.
 * node verify_hoggar_shadow.cjs [optional-output.json]
 * No dependencies or input certificates. All algebra is over Z[sqrt(2),i].
 * The 4-qubit computational basis is j=0,...,15; the flag is the high bit.
 * P_v=i^popcount(x&z) X^x Z^z, v=x+16*z, x,z in F_2^4.
 * h=(-1+2i,1,1,1,1,1,1,1)/sqrt(12).
 * Psi=(|0>h+exp(i*pi/4)|1>conj(h))/sqrt(2)=w/sqrt(48).
 */
'use strict';
const fs=require('fs'),path=require('path');
const assert=(v,s)=>{if(!v)throw new Error(s);};
const zero=()=>[0,0,0,0]; // (a+b sqrt(2)) + i(c+d sqrt(2))
const add=(a,b)=>a.map((x,k)=>x+b[k]);
const neg=a=>a.map(x=>-x);
const conj=a=>[a[0],a[1],-a[2],-a[3]];
const mul=(a,b)=>[
 a[0]*b[0]+2*a[1]*b[1]-a[2]*b[2]-2*a[3]*b[3],
 a[0]*b[1]+a[1]*b[0]-a[2]*b[3]-a[3]*b[2],
 a[0]*b[2]+2*a[1]*b[3]+a[2]*b[0]+2*a[3]*b[1],
 a[0]*b[3]+a[1]*b[2]+a[2]*b[1]+a[3]*b[0]
];
const eq=(a,b)=>a.every((x,k)=>x===b[k]);
const phases=[[1,0,0,0],[0,0,1,0],[-1,0,0,0],[0,0,-1,0]];
function pop(v){let s=0;while(v){s++;v&=v-1;}return s;}
function symp(u,v){return (pop((u&15)&(v>>4))+pop((v&15)&(u>>4)))&1;}
function phase(v,j){const x=v&15,z=v>>4;return (pop(x&z)+2*pop(z&j))&3;}
function span(basis){let s=[0];for(const b of basis)if(!s.includes(b))s=s.concat(s.map(x=>x^b));return s.sort((a,b)=>a-b);}
function dimension(vs){return Math.log2(span(vs).length);}
function histogram(a){const h={};for(const v of a)h[v]=(h[v]||0)+1;return h;}
const w=Array.from({length:16},(_,j)=>j===0?[0,-1,0,2]:j<8?[0,1,0,0]:j===8?[1,0,-3,0]:[1,0,1,0]);
let norm=zero();for(const a of w)norm=add(norm,mul(conj(a),a));
assert(eq(norm,[48,0,0,0]),'Incorrect exact state norm');

// Verify each monomial matrix is a Hermitian involution, and every pair has
// precisely the claimed symplectic commutator sign, on every basis vector.
for(let v=0;v<256;v++)for(let j=0;j<16;j++){
 const a=phase(v,j),b=phase(v,j^(v&15));
 assert(((a+b)&3)===0,'Pauli square/adjoint phase');
}
for(let u=0;u<256;u++)for(let v=0;v<256;v++)for(let j=0;j<16;j++){
 const uv=(phase(v,j)+phase(u,j^(v&15)))&3;
 const vu=(phase(u,j)+phase(v,j^(u&15)))&3;
 assert(((uv-vu+4)&3)===2*symp(u,v),'Pauli commutator phase');
}

const moments=[],high=[],low=[],zeros=[];
for(let v=0;v<256;v++){
 let numerator=zero();
 for(let j=0;j<16;j++)numerator=add(numerator,mul(conj(w[j^(v&15)]),mul(phases[phase(v,j)],w[j])));
 assert(numerator.every(Number.isSafeInteger),'Exact-integer arithmetic bound exceeded');
 moments.push({label:v,numerator,denominator:48});
 if(v===0){assert(eq(numerator,[48,0,0,0]),'Identity expectation');continue;}
 if(eq(numerator,zero()))zeros.push(v);
 else if(eq(numerator,[16,0,0,0]))low.push(v);
 else if(eq(numerator,[-16,0,0,0]))low.push(-v);
 else if(eq(numerator,[0,16,0,0]))high.push(v);
 else if(eq(numerator,[0,-16,0,0]))high.push(-v);
 else throw new Error('Unexpected exact moment '+JSON.stringify({v,numerator}));
}
assert(high.length===36&&low.length===63&&zeros.length===156,'Moment multiplicities');
assert(36*2+63===15*9,'Pure-state Pauli purity check');
const H=new Set(high.map(Math.abs)),L=new Set(low.map(Math.abs));
const flagZ=128;
assert([...H].every(v=>symp(v,flagZ)===1),'High labels must anticommute with flag Z');
assert([...L].every(v=>symp(v,flagZ)===0),'Low labels must commute with flag Z');
const projectedLow=[...L].map(v=>(v&7)+8*((v>>4)&7));
assert(projectedLow.every(v=>v!==0)&&new Set(projectedLow).size===63,'Low projection is not a bijection onto nonzero F_2^6');

// All totally isotropic subspaces are generated from the zero space by one
// commuting extension at a time. A canonical sorted list removes duplicates.
// Every commuting Pauli family extends to a dimension-4 isotropic subspace.
let spaces=[[0]],spaceCounts=[1];
for(let k=0;k<4;k++){
 const next=new Map();
 for(const s of spaces)for(let v=1;v<256;v++){
  if(s.includes(v)||!s.every(u=>symp(u,v)===0))continue;
  const t=s.concat(s.map(u=>u^v)).sort((a,b)=>a-b);
  next.set(t.join(','),t);
 }
 spaces=[...next.values()];spaceCounts.push(spaces.length);
}
assert(JSON.stringify(spaceCounts)===JSON.stringify([1,255,5355,11475,2295]),'Isotropic-subspace count');
for(const s of spaces){
 assert(s.length===16&&dimension(s)===4,'Lagrangian dimension');
 assert(s.every(u=>s.every(v=>symp(u,v)===0)),'Lagrangian not isotropic');
}
const intersections=spaces.map(s=>({space:s,high:s.filter(v=>H.has(v)),low:s.filter(v=>L.has(v))}));
const maxHigh=Math.max(...intersections.map(t=>t.high.length));
const maxLow=Math.max(...intersections.map(t=>t.low.length));
assert(maxHigh===7&&maxLow===7,'Independent-set maxima');
const optimal=intersections.filter(t=>t.high.length===7);
assert(optimal.length===72,'Expected 72 maximum high independent sets');
const highCoverage=Array(256).fill(0),lowCoverage=Array(256).fill(0),allCoverage=Array(256).fill(0);
for(const t of optimal){
 assert(dimension(t.high)===4,'Seven high labels do not span their unique Lagrangian');
 assert(JSON.stringify(span(t.high))===JSON.stringify(t.space),'Span mismatch');
 assert(t.low.length===7,'Expected seven low labels in every optimal span');
 assert(t.space.filter(v=>v!==0&&!H.has(v)&&!L.has(v)).length===1,'Expected one zero-moment label per optimal span');
 for(const v of t.space){if(v)allCoverage[v]++;if(H.has(v))highCoverage[v]++;if(L.has(v))lowCoverage[v]++;}
}
assert([...H].every(v=>highCoverage[v]===14),'High coverage must be 14');
assert([...L].every(v=>lowCoverage[v]===8),'Low coverage must be 8');

// Exact strong-regularity data are supplementary; no graph-name/isomorphism
// assertion is inferred from these parameters alone.
const vertices=[...H].sort((a,b)=>a-b);
const degrees=vertices.map(u=>vertices.filter(v=>symp(u,v)).length),adjCommon=[],nonadjCommon=[];
for(let i=0;i<36;i++)for(let j=i+1;j<36;j++){
 const c=vertices.filter(v=>symp(v,vertices[i])&&symp(v,vertices[j])).length;
 (symp(vertices[i],vertices[j])?adjCommon:nonadjCommon).push(c);
}
assert(degrees.every(x=>x===14)&&adjCommon.every(x=>x===4)&&nonadjCommon.every(x=>x===6),'SRG parameters');
const profileHistogram={};
for(const t of intersections){const key=t.high.length+','+t.low.length;profileHistogram[key]=(profileHistogram[key]||0)+1;}
// Independently compress every physical Pauli to the full two-dimensional
// code V=(|0>h, exp(i*pi/4)|1>conj(h)), using raw columns of norm sqrt(24).
const frame=[w.map((a,j)=>j<8?a:zero()),w.map((a,j)=>j>=8?a:zero())];
const classes={I:[],X:[],Y:[],Z:[],zero:[]},compressions=[];
for(let v=0;v<256;v++){
 const b=Array.from({length:4},zero);
 for(let a=0;a<2;a++)for(let c=0;c<2;c++)for(let j=0;j<16;j++)
  b[2*a+c]=add(b[2*a+c],mul(conj(frame[a][j^(v&15)]),mul(phases[phase(v,j)],frame[c][j])));
 const co=[add(b[0],b[3]),add(b[1],b[2]),mul(phases[1],add(b[1],neg(b[2]))),add(b[0],neg(b[3]))];
 const nz=co.map((a,k)=>a.some(Boolean)?k:-1).filter(k=>k>=0);
 assert(nz.length<=1,'Compressed Pauli is not one logical axis');
 if(!nz.length){classes.zero.push(v);compressions.push({label:v,axis:'zero',numerator:zero(),denominator:48});continue;}
 const axis=['I','X','Y','Z'][nz[0]],c=co[nz[0]];
 assert([48,16].includes(Math.abs(c[0]))&&c.slice(1).every(x=>x===0)||Math.abs(c[1])===16&&[c[0],c[2],c[3]].every(x=>x===0),'Unexpected compression scalar');
 classes[axis].push(v);compressions.push({label:v,axis,numerator:c,denominator:48});
}
assert(JSON.stringify(Object.values(classes).map(a=>a.length))===JSON.stringify([64,36,36,64,56]),'Compression multiplicities');
assert(classes.I.every(v=>v===0||L.has(v))&&classes.X.every(v=>H.has(v)),'I/X compression classes');
assert(classes.Y.every(v=>H.has(v^flagZ)),'Y class is not S_flag image of X class');
const xSpaces=optimal.map(t=>t.space);
const ySpaces=xSpaces.map(s=>s.map(v=>v^((v&8)?flagZ:0)).sort((a,b)=>a-b));
const zSpaces=spaces.filter(s=>s.includes(flagZ));
assert(zSpaces.length===135,'Flag-Z cover cardinality');
for(const s of ySpaces)assert(s.every(u=>s.every(v=>symp(u,v)===0)),'S_flag transformed span not isotropic');
const axisCovers={X:xSpaces,Y:ySpaces,Z:zSpaces},axisCoverage={};
for(const axis of ['X','Y','Z']){
 const cover=axisCovers[axis],cov=Array(256).fill(0);for(const s of cover)for(const v of s)cov[v]++;
 assert(cov[0]===cover.length,'Identity coverage');
 for(const v of classes.I)if(v!==0)assert(cov[v]===(axis==='Z'?15:8),'I-class coverage');
 for(const v of classes[axis]){
  if(axis==='Z')assert(cov[v]===(v===flagZ?135:15),'Z-class coverage');
  else assert(cov[v]===14,'X/Y class coverage');
 }
 axisCoverage[axis]={numberOfSpans:cover.length,allCoordinates:cov};
}
const report={
 schema:'hoggar-shadow-exact-v1',status:'PASS',
 convention:'P_(x+16z)=i^popcount(x&z) X^x Z^z; flag is computational bit 3; ring [a,b,c,d]=(a+b sqrt(2))+i(c+d sqrt(2))',
 stateNumerators:w,stateNormSquared:48,
 signedHighLabels:high,signedLowLabels:low,zeroLabels:zeros,
 moments,multiplicities:{high:36,low:63,zero:156},
 flagZ,lowProjectionNonzeroF2sixBijection:true,
 isotropicSubspaceCounts:spaceCounts,lagrangianCount:spaces.length,
 maxIndependentHigh:maxHigh,maxIndependentLow:maxLow,
 maximumHighIndependentSets:optimal.map(t=>t.high),
 maximumHighSpans:optimal.map(t=>t.space),
 optimalSpanLowSets:optimal.map(t=>t.low),
 highCoverage:vertices.map(v=>[v,highCoverage[v]]),
 lowCoverage:[...L].sort((a,b)=>a-b).map(v=>[v,lowCoverage[v]]),
 zeroCoverageHistogram:histogram(zeros.map(v=>allCoverage[v])),
 lagrangianIntersectionProfileHistogram:profileHistogram,
 codeCompression:{basisDescription:'V=(|0>h, exp(i*pi/4)|1>conj(h))',classes,entries:compressions},
 logicalAxisCovers:axisCovers,logicalAxisCoverage:axisCoverage,
 srg:{vertices:36,degree:14,lambda:4,mu:6},
 notes:[
  'All 256 Pauli moments, phases, and 2295 maximal commuting spaces are checked exactly; no numerical optimizer or seed file is used.',
  'Uniformly choosing one of the 72 displayed spans covers each high coordinate with probability 14/72=7/36 and each low coordinate with probability 8/72=1/9.',
  'Low alpha=7 is checked independently by exhaustive Lagrangians and by the low projection being a bijection onto the nonzero three-qubit Pauli labels.',
  'All code compressions are a scalar times one logical I/X/Y/Z or zero. The X/Y covers have 72 spans each; Z has 135. These exact finite covers support the analytic Bloch-vector mixing proof for every state in the two-dimensional code.',
  'Finite enumeration is a certificate for this explicit state and graph. It does not claim a Clifford equivalence to the numerical discovery state or a graph identity from SRG parameters.'
 ]
};
const out=process.argv[2]||path.join(__dirname,'hoggar_shadow_checks.json');
fs.writeFileSync(out,JSON.stringify(report,null,2));
console.log(JSON.stringify({status:report.status,output:out,multiplicities:report.multiplicities,spaceCounts,maxHigh,maxLow,maximumHighSets:optimal.length,highCoverage:14,lowCoverage:8,profiles:profileHistogram,compressionCounts:Object.fromEntries(Object.entries(classes).map(([k,v])=>[k,v.length])),axisCoverSizes:Object.fromEntries(Object.entries(axisCovers).map(([k,v])=>[k,v.length]))}));
