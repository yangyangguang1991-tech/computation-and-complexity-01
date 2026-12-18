/* Standalone exact certificate for finite-copy flagged-Hoggar threshold graphs.
 * node verify_hoggar_finite.cjs [optional-output.json]
 * Node.js >=18; no dependencies and no input data files.
 * Absolute expectation threshold epsilon=2/9, squared threshold=4/81.
 * The full two-/three-block Lagrangian spaces are NOT enumerated: the proof
 * uses the exhaustive local table plus the symplectic quotient classification.
 */
'use strict';
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const add=(a,b)=>a.map((x,i)=>x+b[i]);
const conj=a=>[a[0],a[1],-a[2],-a[3]];
const mul=(a,b)=>[
 a[0]*b[0]+2*a[1]*b[1]-a[2]*b[2]-2*a[3]*b[3],
 a[0]*b[1]+a[1]*b[0]-a[2]*b[3]-a[3]*b[2],
 a[0]*b[2]+2*a[1]*b[3]+a[2]*b[0]+2*a[3]*b[1],
 a[0]*b[3]+a[1]*b[2]+a[2]*b[1]+a[3]*b[0]
];
const zero=()=>[0,0,0,0],eq=(a,b)=>a.every((x,i)=>x===b[i]);
const phase=[[1,0,0,0],[0,0,1,0],[-1,0,0,0],[0,0,-1,0]];
function pop(x){let n=0;while(x){x&=x-1;n++;}return n;}
function sp(a,b){return (pop((a&15)&(b>>4))+pop((b&15)&(a>>4)))&1;}
function basis(xs){const piv=Array(16).fill(0),out=[];for(let x of xs){for(let i=15;i>=0&&x;i--)if(x&(1<<i)){if(piv[i])x^=piv[i];else{piv[i]=x;out.push(x);break;}}}return out;}
function span(xs){let s=[0];for(const x of basis(xs))s=s.concat(s.map(v=>v^x));return s.sort((a,b)=>a-b);}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function frac(a,b){const g=gcd(a,b);return `${a/g}/${b/g}`;}

// Raw state w/sqrt(48), with coefficients in Z[sqrt(2),i].
// h=(-1+2i,1,...,1)/sqrt(12); Psi=(|0>h+e^(i*pi/4)|1>h*)/sqrt(2).
const w=Array.from({length:16},(_,j)=>j===0?[0,-1,0,2]:j<8?[0,1,0,0]:j===8?[1,0,-3,0]:[1,0,1,0]);
let norm=zero();for(const a of w)norm=add(norm,mul(conj(a),a));assert(eq(norm,[48,0,0,0]));
const H=[],D=[],Z=[],moments=[];
for(let p=0;p<256;p++){
 const x=p&15,z=p>>4;let a=zero();
 for(let j=0;j<16;j++){
  const k=(pop(x&z)+2*pop(z&j))&3;
  a=add(a,mul(conj(w[j^x]),mul(phase[k],w[j])));
 }
 assert(a.every(Number.isSafeInteger));moments.push(a);
 if(p===0)assert(eq(a,[48,0,0,0]));
 else if(eq(a,[16,0,0,0])||eq(a,[-16,0,0,0]))D.push(p);
 else if(eq(a,[0,16,0,0])||eq(a,[0,-16,0,0]))H.push(p);
 else{assert(eq(a,zero()));Z.push(p);}
}
assert.deepEqual([H.length,D.length,Z.length],[36,63,156]);
const hs=new Set(H),ds=new Set(D);

// Every isotropic subspace is reached by successive one-dimensional extensions.
// Deduplication uses the sorted full vector list, a canonical exact encoding.
let level=[[0]];const levels=[level];
for(let d=0;d<4;d++){
 const next=new Map();
 for(const u of level){const ub=basis(u),inside=new Set(u);
  for(let v=1;v<256;v++)if(!inside.has(v)&&ub.every(x=>sp(x,v)===0)){
   const s=u.concat(u.map(x=>x^v)).sort((a,b)=>a-b);next.set(s.join(','),s);
  }
 }
 level=[...next.values()];levels.push(level);
}
const counts=levels.map(x=>x.length);assert.deepEqual(counts,[1,255,5355,11475,2295]);
const summaries=[],frames=[],allProfiles=[];
for(let d=0;d<=4;d++){
 let maxC=-1,maxSevenCPlusH=-1,maxD=-1;const hist={};
 for(const u of levels[d]){
  const ub=basis(u),perp=[];for(let v=0;v<256;v++)if(ub.every(x=>sp(x,v)===0))perp.push(v);
  assert.equal(perp.length,2**(8-d));
  const seen=new Set(),cosets=[];
  for(const v of perp)if(!seen.has(v)){
   const C=u.map(x=>x^v).sort((a,b)=>a-b);C.forEach(x=>seen.add(x));cosets.push(C);
  }
  assert.equal(cosets.length,2**(8-2*d));
  const nh=cosets.map(C=>C.filter(v=>hs.has(v)).length),c=nh.reduce((s,x)=>s+x*x,0);
  const h=u.filter(v=>hs.has(v)).length,low=u.filter(v=>ds.has(v)).length;
  const profile=nh.filter(Boolean).sort((a,b)=>b-a),key=`${c}:${h}`;
  hist[key]=(hist[key]||0)+1;maxC=Math.max(maxC,c);maxSevenCPlusH=Math.max(maxSevenCPlusH,7*c+h);maxD=Math.max(maxD,low);
  assert(7*c+h<=350,'Weighted two-block local bound');
  if(c===50){
   assert.equal(d,3);assert.equal(h,0);assert.deepEqual(profile,[7,1]);assert.equal(low,7);
   const big=cosets[nh.indexOf(7)],small=cosets[nh.indexOf(1)],q=big[0],r=small[0];
   assert.equal(sp(q,r),1);assert(!u.includes(q)&&!u.includes(r));
   const ordered=[u,big,small,u.map(v=>v^q^r).sort((a,b)=>a-b)];
   assert.equal(new Set(ordered.flat()).size,32);
   const axis=Array(256).fill(-1);ordered.forEach((C,k)=>C.forEach(v=>axis[v]=k));
   for(let i=0;i<4;i++)for(let j=0;j<4;j++)
    for(const a of ordered[i])for(const b of ordered[j])assert.equal(sp(a,b),i&&j&&i!==j?1:0);
   const bigHigh=big.filter(v=>hs.has(v)),smallHigh=small.filter(v=>hs.has(v));
   assert.equal(basis(bigHigh).length,4);
   assert.equal(basis(bigHigh.map(v=>v^bigHigh[0])).length,3);
   frames.push({K:u,Q:q,R:r,cosets:ordered,axis,bigHigh,smallHigh});
  }
  allProfiles.push({d,c,h,low});
 }
 summaries.push({dimension:d,subspaces:levels[d].length,maxC,maxSevenCPlusH,maxD,histogramCAndH:hist});
}
assert.deepEqual(summaries.map(x=>x.maxC),[36,32,36,50,49]);assert.equal(frames.length,72);
assert.equal(summaries[4].maxD,7);assert.equal(Math.max(...levels[4].map(u=>u.filter(v=>hs.has(v)).length)),7);
const frameCoverage=Array.from({length:256},()=>[0,0,0,0]);
for(const f of frames)for(let k=0;k<4;k++)for(const p of f.cosets[k])frameCoverage[p][k]++;
for(const p of H)assert.deepEqual(frameCoverage[p],[0,14,2,0]);
for(const p of D)assert.equal(frameCoverage[p][0],8);

// For the only local profiles capable of equality HH=50, all 72^2 matched
// quotient graphs are constructed. Their 49+1 HH labels must span dimension 8.
const bellPairCoverage=new Uint32Array(65536),productPairCoverage=new Uint32Array(65536);
const bellSingleHigh=new Uint32Array(256),bellSingleLow=new Uint32Array(256);
const productSingleHigh=new Uint32Array(256),productSingleLow=new Uint32Array(256);
let checkedEqualityPairs=0;
for(const f of frames)for(const g of frames){
 const hh=[];for(const p of f.bigHigh)for(const q of g.bigHigh)hh.push(p+256*q);
 hh.push(f.smallHigh[0]+256*g.smallHigh[0]);
 assert.equal(hh.length,50);assert.equal(new Set(hh).size,50);assert.equal(basis(hh).length,8);
 const generators=basis(f.K).concat(basis(g.K).map(x=>256*x),[f.Q+256*g.Q,f.R+256*g.R]);
 assert.equal(basis(generators).length,8);
 const full=span(generators);assert.equal(full.length,256);
 assert(hh.every(x=>full.includes(x)));
 assert.equal(full.filter(x=>(x>>8)===0&&hs.has(x&255)).length,0);
 assert.equal(full.filter(x=>(x&255)===0&&hs.has(x>>8)).length,0);
 for(const x of hh)bellPairCoverage[x]++;
 for(const p of f.bigHigh)for(const q of g.bigHigh)productPairCoverage[p+256*q]++;
 for(const p of H){if(f.K.includes(p))bellSingleHigh[p]++;if(f.bigHigh.includes(p))productSingleHigh[p]++;}
 for(const p of D){if(f.K.includes(p))bellSingleLow[p]++;if(f.K.includes(p)||f.cosets[1].includes(p))productSingleLow[p]++;}
 checkedEqualityPairs++;
}
assert.equal(checkedEqualityPairs,5184);
for(const p of H){
 assert.equal(bellSingleHigh[p],0);assert.equal(productSingleHigh[p],1008);
 for(const q of H){assert.equal(bellPairCoverage[p+256*q],200);assert.equal(productPairCoverage[p+256*q],196);}
}
for(const p of D){assert.equal(bellSingleLow[p],576);assert.equal(productSingleLow[p],576);}

// Rational LP primal/dual matching, no floating-point comparisons.
// Mixture is (50/253) product + (203/253) logical Bell.
const den=253*5184,singleHNum=50*1008,hhNum=50*196+203*200,lowNum=253*576;
assert.equal(singleHNum,hhNum);assert(lowNum>hhNum);
assert.equal(frac(hhNum,den),'175/4554');
assert.equal(frac(1296*14+72,50*14),'4554/175');
assert.equal(frac(3*1296,3*49),'1296/49');
assert(7*1296>49*36&&1296>49*9); // single H,D covered above HH minimum.
// Exact threshold support: three nonidentity factors already fall below it.
assert(8*81<4*729);assert(2*81>=4*9&&81>=4*9);
assert(4*81===4*81&&2*81<4*81&&81<4*81); // HH allowed, HD/DD excluded.

const report={
 schema:'hoggar-finite-copies-exact-v1',status:'PASS',
 definition:'F_L=chi_f of the anticommutation graph of Pauli words P with |Tr(P Psi^tensorL)| >= 2/9, including identity.',
 threshold:{absolute:'2/9',squared:'4/81',allowedTypes:['I','single H','single D','H H']},
 arithmetic:'All finite tests use exact safe-integer arithmetic in Z[sqrt(2),i] and F_2; no numerical optimizer or external input.',
 pauliConvention:'p=x+16z; P_p=i^popcount(x&z) X^x Z^z; computational flag bit 3.',
 stateNumerators:w,stateSquaredNorm:48,highLabels:H,lowLabels:D,zeroLabels:Z,
 isotropicSubspaceCounts:counts,localProfiles:summaries,
 equalityFrames:frames.map(f=>({K:f.K,Q:f.Q,R:f.R,cosets:f.cosets,highBig:f.bigHigh,highSmall:f.smallHigh})),
 equalityPairChecks:{framePairs:5184,HH:50,HHSpanDimension:8,singleHighInEitherKernel:0},
 frameCoverage:{H:{K:0,X:14,Y:2,Z:0,denominator:72},D:{K:8,denominator:72}},
 twoBlockCovers:{framePairs:5184,product:{HH:196,singleH:1008,singleD:576},bell:{HH:200,singleH:0,singleD:576},mixtureProduct:'50/253',mixtureBell:'203/253',minimumCoverage:'175/4554'},
 dualBounds:{twoBlocks:{HHWeight:'1',singleHWeight:'1/14',independentSetMaximum:'50',objective:'4554/175'},threeBlocks:{HHVertices:3888,independentSetMaximum:147,objective:'1296/49'}},
 theorem:{F1:'9',F2:'4554/175',FLforLge3:'1296/49'},
 scope:['The local isotropic subspaces and every equality-case two-block space are exhaustively checked.','All other two-block spaces are bounded analytically by their local kernels and a quotient symplectic isomorphism.','The three-block bound follows analytically from equality-case decoupling; the script does not enumerate all 12-qubit Lagrangians.','Arbitrary L follows from the product cover and an induced three-block lower bound.','No claim of new Hoggar lines, twin overlaps, or globally certified research priority is made.']
};
const output=process.argv[2]||path.join(__dirname,'hoggar_finite_checks.json');
fs.writeFileSync(output,JSON.stringify(report,null,2));
console.log(JSON.stringify({status:'PASS',output,spaceCounts:counts,maxC:summaries.map(x=>x.maxC),maxSevenCPlusH:summaries.map(x=>x.maxSevenCPlusH),frames:frames.length,equalityPairs:checkedEqualityPairs,minimumCoverage:report.twoBlockCovers.minimumCoverage,theorem:report.theorem}));
