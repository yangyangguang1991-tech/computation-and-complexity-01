"use strict";
// Independent implementation: no import of formula, FWHT, or certificate generator.
const fs=require('node:fs'),path=require('node:path');
const B=(a,b)=>((a&1)*((b>>1)&1)+((a>>1)&1)*(b&1))%2;
const parity=a=>a.reduce((x,y)=>x+y,0)%2;
const memo=new Map();
function loss8(counts){const key=counts.join();if(memo.has(key))return memo.get(key);const n=counts.reduce((x,y)=>x+y,0),eta=n%2,total=counts.reduce((a,c,j)=>a^((c%2)?j:0),0);let delta=0n;
 for(let v=0;v<4;v++){const c=(((v>>1)&1)^(eta*(v&1)))|((v&1)<<1),desired=1^B(total,c),res=[];
  for(let shifted=0;shifted<2;shifted++){let dp=Array(8).fill(0n);dp[0]=1n;
   for(let a=0;a<4;a++)for(let j=0;j<counts[a];j++){const next=Array(8).fill(0n);for(let state=0;state<8;state++)for(let p=1;p<4;p++){const target=((state>>1)^p)*2+((state&1)^B(a,p)),q=p^c^(shifted?a:0),weight=q?1n:3n;next[target]+=dp[state]*weight;}dp=next;}
   res.push(dp[v*2+desired]);
  }delta+=res[1]-res[0];
 }
 const ans=-8n*delta;memo.set(key,ans);return ans;
}
function vectors(caps){let out=[[]];for(const cap of caps)out=out.flatMap(p=>Array.from({length:cap+1},(_,i)=>[...p,i]));return out;}
function choose(n,k){if(n===2&&k===1)return 2n;return 1n;}
function difference(par,alpha){let out=0n;for(const m of vectors(alpha)){const sign=parity(alpha.map((a,j)=>a-m[j]))?-1n:1n,coef=m.reduce((x,v,j)=>x*choose(alpha[j],v),1n);out+=sign*coef*loss8(par.map((a,j)=>a+2*m[j]));}return out;}
function canonicalFamilies(c){const n=c.reduce((x,y)=>x+y,0),a=[[n,0,0,0],[n-1,1,0,0],[n-1,0,1,0],[n-1,0,0,1]];if(n%2)a.push([0,0,1,n-1],[0,n-1,0,1],[0,1,n-1,0]);else a.push([0,0,n-1,1],[0,n-1,0,1],[1,0,0,n-1]);return a;}
function classify(c,free){const same=(a,b)=>a.every((v,j)=>v===b[j]);const families=canonicalFamilies(c);for(let i=0;i<families.length;i++)if(same(c,families[i])&&free.every(j=>{const d=c.slice();d[j]+=2;return same(d,canonicalFamilies(d)[i]);}))return i===0?'identity':'two_sided_local';
 const n=c.reduce((x,y)=>x+y,0);if(free.length)throw Error('unclassified infinite zero region '+c);
 if(n===2&&[[0,2,0,0],[0,0,2,0],[0,1,1,0]].some(a=>same(a,c)))return'exception_n2';
 if(n===4&&[[2,2,0,0],[2,0,2,0],[0,2,2,0]].some(a=>same(a,c)))return'exception_n4';
 throw Error('unclassified finite zero '+c);
}
function verify(certificateFile){const saved=JSON.parse(fs.readFileSync(certificateFile,'utf8'));let coefficients=0,nonnegative=0,nonzero=0,zeroBoxes=0,smallCases=0;const zeroClasses={},details=[];
 for(const row of saved.rows){const p=row.par,independent=[];
  for(let supportMask=0;supportMask<16;supportMask++){const active=[0,1,2,3].filter(j=>(supportMask>>j)&1);const values=[];
   for(let vertex=0;vertex<(1<<active.length);vertex++){const alpha=[0,0,0,0];for(let j=0;j<active.length;j++)alpha[active[j]]=1+((vertex>>j)&1);const raw=difference(p,alpha),den=8n**BigInt(alpha.reduce((x,y)=>x+y,0));if(raw%den)throw Error('noninteger normalized difference');values.push(raw/den);}
   for(let mask=0;mask<(1<<active.length);mask++){let c=0n;for(let sub=mask;;sub=(sub-1)&mask){const sign=parity(active.map((_,j)=>((mask>>j)&1)-((sub>>j)&1)))?-1n:1n;c+=sign*values[sub];if(!sub)break;}const degree=active.filter((_,j)=>(mask>>j)&1).length,den=6n**BigInt(degree);if(c%den)throw Error('noninteger interpolation');c/=den;if(c<0n)throw Error('negative coefficient');coefficients++;nonnegative++;if(c)nonzero++;independent.push({support:active,monomial:active.filter((_,j)=>(mask>>j)&1),coefficient:String(c)});}
  }
  if(JSON.stringify(independent)!==JSON.stringify(row.polynomialCertificate))throw Error('certificate disagreement for '+p);
  const positive=[];for(const m of vectors([2,2,2,2]))if(difference(p,m)>0n)positive.push(m);
  const le=(a,b)=>a.every((x,j)=>x<=b[j]);const minimal=positive.filter(a=>!positive.some(b=>a.join()!==b.join()&&le(b,a)));
  const canonicalSort=a=>a.map(v=>v.join()).sort().join(';');if(canonicalSort(minimal)!==canonicalSort(row.minimalPositiveDifferences))throw Error('minimal set');
  for(const m of vectors([2,2,2,2])){const c=p.map((a,j)=>a+2*m[j]),zero=!minimal.some(a=>le(a,m));if(zero!==(loss8(c)===0n))throw Error('binomial correspondence');smallCases++;if(zero){zeroBoxes++;const free=m.map((a,j)=>a===2?j:-1).filter(j=>j>=0),kind=classify(c,free);zeroClasses[kind]=(zeroClasses[kind]||0)+1;}}
  details.push({par:p,coefficients:independent.length,nonzero:independent.filter(x=>x.coefficient!=='0').length});
 }
 // Large-count checks exercise the exact DP beyond the interpolation cube.
 let randomSeed=0x2468abcd;const rand=()=>{randomSeed^=randomSeed<<13;randomSeed^=randomSeed>>>17;randomSeed^=randomSeed<<5;return randomSeed>>>0;};let largeChecks=0,maxBits=0;
 for(let sample=0;sample<400;sample++){const c=Array.from({length:4},()=>rand()%30),n=c.reduce((a,b)=>a+b,0),loss=loss8(c);if(loss<=0n)throw Error('unexpected large nonlocal equality');maxBits=Math.max(maxBits,loss.toString(2).length);largeChecks++;}
 const result={status:'PASS',method:'Independent integer DP plus finite-difference interpolation; no shared mathematical helper imports',coefficients,nonnegative,nonzero,smallCountClasses:smallCases,zeroBoxes,zeroClasses,largeCountChecks:largeChecks,maxExactIntegerBits:maxBits,details};return result;
}
if(require.main===module){const result=verify(path.join(__dirname,'shadow_hessian_certificate.json'));fs.writeFileSync(path.join(__dirname,'shadow_hessian_independent_checks.json'),JSON.stringify(result,null,2));console.log(JSON.stringify(result));}
module.exports={loss8,verify};
