'use strict';
// Construct a common squared-Pauli-transfer Clifford mixture for <=4 T rotations.
// Labels are arbitrary-width BigInts, with I,X,Z,Y encoded 0,1,2,3 per qubit.
// The first character of a Pauli string denotes the least-significant qubit.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const assert=(b,m)=>{if(!b)throw Error(m);};
const abs=a=>a<0n?-a:a,mod4=a=>(a%4+4)%4;
function parity(v){let p=0;while(v){v&=v-1n;p^=1;}return p;}
const maskCache=new Map();function evenMask(n){if(!maskCache.has(n))maskCache.set(n,((1n<<BigInt(2*n))-1n)/3n);return maskCache.get(n);}
function swap(v,n){const e=evenMask(n);return((v&e)<<1n)|((v&(e<<1n))>>1n);}
function symplectic(a,b,n){return parity(swap(a,n)&b);}
function applyTransvections(v,axes,n){for(const a of axes)if(symplectic(a,v,n))v^=a;return v;}
const phaseTable=[[0,0,0,0],[0,0,3,1],[0,1,0,3],[0,3,1,0]];
function productPhase(a,b){let t=0;while(a||b){t+=phaseTable[Number(a&3n)][Number(b&3n)];a>>=2n;b>>=2n;}return t%4;}
function parseAxis(v,n){if(typeof v==='bigint'){assert(abs(v)<1n<<BigInt(2*n),'axis exceeds n qubits');return v;}
 if(typeof v==='number'){assert(Number.isSafeInteger(v),'numeric axes must be safe integers; use strings for large labels');return parseAxis(BigInt(v),n);}
 assert(typeof v==='string','axis must be a Pauli string or integer label');const s=v.trim();
 if(/^[+-]?\d+$/.test(s))return parseAxis(BigInt(s),n);
 const negative=s[0]==='-',w=s.replace(/^[+-]/,'').toUpperCase();assert(w.length===n&&/^[IXZY]+$/.test(w),'Pauli strings must have exactly n letters I,X,Z,Y');let a=0n;for(let j=0;j<n;j++)a|=BigInt('IXZY'.indexOf(w[j]))<<BigInt(2*j);return negative?-a:a;
}
function pauliString(a,n){const negative=a<0n;a=abs(a);let s='';for(let j=0;j<n;j++){s+='IXZY'[Number(a&3n)];a>>=2n;}return(negative?'-':'')+s;}
function coordinates(v,basis){for(let m=0;m<1<<basis.length;m++){let a=0n;for(let j=0;j<basis.length;j++)if((m>>j)&1)a^=basis[j];if(a===v)return m;}return-1;}
function classify(axes){const basis=[],signs=[],word=[];for(const a of axes){let c=coordinates(abs(a),basis);if(c<0){c=1<<basis.length;basis.push(abs(a));signs.push(a<0n?-1:1);}word.push(c);}return{basis,signs,word,rank:basis.length};}
function solvePairings(vectors,rhs,n){const pivots=new Map();for(let j=0;j<vectors.length;j++){let row=swap(vectors[j],n),b=rhs[j];while(row){const p=row&-row;if(pivots.has(p)){const e=pivots.get(p);row^=e.row;b^=e.b;}else{pivots.set(p,{row,b});break;}}assert(row!==0n||b===0,'inconsistent symplectic affine equations');}
 let w=0n;for(const[p,e]of[...pivots].sort((a,b)=>a[0]>b[0]?-1:1))if(e.b^parity(e.row&w))w|=p;
 for(let j=0;j<vectors.length;j++)assert(symplectic(vectors[j],w,n)===rhs[j],'affine solution check');return w;
}
// At most two transvections per independent vector, keeping all prior images fixed.
function extendIsometry(source,target,n){assert(source.length===target.length,'isometry dimensions');for(let i=0;i<source.length;i++)for(let j=0;j<source.length;j++)assert(symplectic(source[i],source[j],n)===symplectic(target[i],target[j],n),'isometry Gram mismatch');
 const axes=[];for(let j=0;j<source.length;j++){const u=applyTransvections(source[j],axes,n),v=target[j];if(u!==v){if(symplectic(u,v,n))axes.push(u^v);else{const previous=target.slice(0,j),w=solvePairings([...previous,u,v],[...previous.map(p=>symplectic(u,p,n)),1,1],n);axes.push(u^w,w^v);}}
  for(let i=0;i<=j;i++)assert(applyTransvections(source[i],axes,n)===target[i],'extension failed to retain prior images');}return axes;
}
// A Clifford may send the independent Hermitian representatives to prescribed
// signed representatives. Products then fix the dependent sign uniquely.
function canonicalAxes(axes,info,canonicalBasis){return axes.map((axis,index)=>{const mask=info.word[index];let p=0n,c=0n,originalPhase=0,canonicalPhase=0;for(let j=0;j<info.rank;j++)if((mask>>j)&1){originalPhase+=productPhase(p,info.basis[j])+(info.signs[j]<0?2:0);canonicalPhase+=productPhase(c,canonicalBasis[j]);p^=info.basis[j];c^=canonicalBasis[j];}const difference=mod4(originalPhase-canonicalPhase);assert(difference===0||difference===2,'dependent representative phase must be real');const sign=(axis<0n?-1:1)*(difference===2?-1:1);return BigInt(sign)*c;});}
function qsign(a,b){if(a===0n)return b<0n?-1:b>0n?1:0;if(b===0n)return a<0n?-1:1;if(a>0n&&b>0n)return 1;if(a<0n&&b<0n)return-1;const difference=a*a-2n*b*b,s=difference<0n?-1:difference>0n?1:0;return a>0n?s:-s;}
const qsub=(a,b)=>[a[0]-b[0],a[1]-b[1]],qcmp=(a,b)=>qsign(...qsub(a,b));
function localOneQubitProbability(axes){let A=Array.from({length:4},(_,j)=>Array.from({length:4},(_,k)=>j===k?1n:0n)),B=A.map(row=>row.map(()=>0n));
 for(const axis of axes){const a=Number(abs(axis)),sign=axis<0n?-1n:1n,E=B.map(row=>row.map(x=>2n*x)),F=A.map(row=>row.slice());for(let p=1;p<4;p++)if(p<(p^a)&&symplectic(BigInt(a),BigInt(p),1)){const q=p^a,h=BigInt(productPhase(BigInt(a),BigInt(p))===1?-1:1)*sign;for(let k=0;k<4;k++){E[p][k]=A[p][k]-h*A[q][k];F[p][k]=B[p][k]-h*B[q][k];E[q][k]=h*A[p][k]+A[q][k];F[q][k]=h*B[p][k]+B[q][k];}}A=E;B=F;}
 const multiplier=16n/(2n**BigInt(axes.length));return Array.from({length:3},(_,j)=>Array.from({length:3},(_,k)=>[multiplier*(A[j+1][k+1]**2n+2n*B[j+1][k+1]**2n),multiplier*2n*A[j+1][k+1]*B[j+1][k+1]]));
}
const permutations3=[[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]];
function birkhoff3(matrix){const m=matrix.map(row=>row.map(x=>x.slice())),result=[];let mass=[16n,0n];while(qsign(...mass)>0){const p=permutations3.find(p=>p.every((out,col)=>qsign(...m[out-1][col])>0));assert(p,'Birkhoff matching missing');let w=m[p[0]-1][0];for(let col=1;col<3;col++)if(qcmp(m[p[col]-1][col],w)<0)w=m[p[col]-1][col];w=w.slice();result.push({weight:w,permutation:p});for(let col=0;col<3;col++)m[p[col]-1][col]=qsub(m[p[col]-1][col],w);mass=qsub(mass,w);assert(result.length<=5,'unexpected Birkhoff support length');}
 assert(m.every(row=>row.every(v=>qsign(...v)===0)),'Birkhoff residue');return result;
}
let certificateCache,certificateHash;const smallLifts=new Map();
function certificateRows(){if(!certificateCache){require('./verify_t_count_boundary.cjs').verify();const bytes=fs.readFileSync(path.join(__dirname,'four_t_exact_certificate.json'));certificateHash=crypto.createHash('sha256').update(bytes).digest('hex');certificateCache=JSON.parse(bytes).reports;}return certificateCache;}
function liftColumns(columns,n){const key=n+':'+columns.join(',');if(!smallLifts.has(key))smallLifts.set(key,extendIsometry(columns.map((_,j)=>1n<<BigInt(j)),columns.map(BigInt),n));return smallLifts.get(key);}
function bernoulliMixture(rotations){let terms=[{weight:[16n,0n],axes:[]}];for(const{axis,p}of rotations){if(p===0)continue;if(p===1){for(const t of terms)t.axes.push(axis);}else{assert(p===0.5,'dyadic Bernoulli parameter');terms=terms.flatMap(t=>[{weight:t.weight.map(v=>v/2n),axes:t.axes.slice()},{weight:t.weight.map(v=>v/2n),axes:[...t.axes,axis]}]);}}return terms;}
function compileFourT(n,inputAxes){assert(Number.isSafeInteger(n)&&n>=1,'n must be a positive safe integer');assert(Array.isArray(inputAxes)&&inputAxes.length<=4,'the theorem guarantees circuits with at most four T rotations');const signed=inputAxes.map(a=>parseAxis(a,n)),axes=signed.filter(a=>a!==0n),info=classify(axes);let terms,branch,metadata={};
 if(info.rank===axes.length){terms=bernoulliMixture(axes.map(axis=>({axis:abs(axis),p:0.5})));branch='independent_axes';}
 else if(info.rank<=2){const commuting=info.rank<2||!symplectic(info.basis[0],info.basis[1],n);if(commuting){const counts=new Map();for(const a of axes)counts.set(abs(a),(counts.get(abs(a))||0)+(a<0n?-1:1));terms=bernoulliMixture([...counts].map(([axis,count])=>({axis,p:mod4(count)===0?0:mod4(count)===2?1:0.5})));branch='commuting_rank_at_most_two';}
 else{const canonicalBasis=[1n,2n],S=extendIsometry(canonicalBasis,info.basis,n),canonical=canonicalAxes(axes,info,canonicalBasis);terms=birkhoff3(localOneQubitProbability(canonical)).map(t=>({weight:t.weight,axes:liftColumns([t.permutation[0],t.permutation[1]],1).map(a=>applyTransvections(a,S,n))}));branch='one_logical_qubit';metadata={canonicalAxes:canonical.map(String),embeddingTransvections:S.map(String)};}}
 else{assert(info.rank===3&&axes.length===4,'uncovered rank case');const gram=symplectic(info.basis[0],info.basis[1],n)+2*symplectic(info.basis[0],info.basis[2],n)+4*symplectic(info.basis[1],info.basis[2],n);const rows=certificateRows(),representative=rows.find(r=>r.gramMask===gram&&r.word.join()===info.word.join()),canonicalBasis=representative.basis.map(BigInt),S=extendIsometry(canonicalBasis,info.basis,n),canonical=canonicalAxes(axes,info,canonicalBasis),r=rows.find(r=>r.gramMask===gram&&r.word.join()===info.word.join()&&r.axes.map(String).join()===canonical.map(String).join());assert(r,'signed canonical representative not found');
 terms=r.mixture.map(t=>({weight:t.weight.slice(0,2).map(v=>BigInt(v)*(16n/BigInt(t.weight[2]))),axes:liftColumns(t.symplecticColumns,r.n).map(a=>applyTransvections(a,S,n))}));branch='rank_three_certificate';metadata={gramMask:gram,word:info.word,dependentSign:r.sign,canonicalAxes:canonical.map(String),embeddingTransvections:S.map(String),certificateSha256:certificateHash};}
 let sum=[0n,0n];for(const t of terms){assert(qsign(...t.weight)>0,'nonpositive output weight');sum=[sum[0]+t.weight[0],sum[1]+t.weight[1]];for(const a of t.axes)assert(a>0n&&a<1n<<BigInt(2*n),'invalid transvection axis');}assert(sum[0]===16n&&sum[1]===0n&&terms.length<=16,'output normalization/support');
 return{status:'CONSTRUCTED',n,TCount:signed.length,effectiveTCount:axes.length,rank:info.rank,branch,inputAxes:signed.map(String),weightConvention:'(a+b*sqrt(2))/16',cliffordConvention:'Apply exp(i*pi*P_axis/4) in the listed order; signs of its Pauli action do not affect squared transfer.',...metadata,mixture:terms.map(t=>({weight:t.weight.map(String),transvectionAxes:t.axes.map(String)}))};
}
function imageOfPauli(result,termIndex,input){return applyTransvections(abs(parseAxis(input,result.n)),result.mixture[termIndex].transvectionAxes.map(BigInt),result.n);}
if(require.main===module){try{const name=process.argv[2];if(!name)throw Error('Usage: node compile_four_t.cjs input.json [output.json]. Input: {"n":4,"axes":["ZIII","IZII","IIZI","IIIZ"]}');const input=JSON.parse(fs.readFileSync(path.resolve(name),'utf8')),result=compileFourT(input.n,input.axes),json=JSON.stringify(result,null,2);if(process.argv[3]){fs.writeFileSync(path.resolve(process.argv[3]),json);console.log(JSON.stringify({status:result.status,n:result.n,branch:result.branch,terms:result.mixture.length,output:path.resolve(process.argv[3])}));}else console.log(json);}catch(e){console.error(e.message);process.exitCode=1;}}
module.exports={compileFourT,imageOfPauli,parseAxis,pauliString};
