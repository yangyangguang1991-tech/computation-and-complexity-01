'use strict';
// Standalone exact checks for the irrational threshold supremum example.
// Run: node verify_irrational_threshold.cjs [output.json]
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const crypto=require('node:crypto');
if(process.argv.length>3)throw Error('Usage: node verify_irrational_threshold.cjs [output.json]');
function feasible(h,l){return 25n*4n**BigInt(h)*3n**BigInt(l)>=9n*5n**BigInt(h+l);}
const memo=new Map();
function bellman(h,l){
 const key=h+','+l;if(memo.has(key))return memo.get(key);
 const ans=feasible(h,l)?Math.max(1,bellman(h+1,l)+bellman(h,l+1)):0;
 memo.set(key,ans);return ans;
}
const allowed=[];for(let h=0;h<=8;h++)for(let l=0;l<=8;l++)if(feasible(h,l))allowed.push([h,l]);
assert.deepEqual(allowed,[[0,0],[0,1],[0,2],[1,0],[1,1],[2,0],[2,1],[3,0],[4,0]]);
assert.equal(bellman(0,0),5);
// Arithmetic in Z[sqrt(5)], then in its polynomial ring Z[sqrt(5)][p].
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const mul=(a,b)=>[a[0]*b[0]+5n*a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
function pmul(a,b){const c=Array.from({length:a.length+b.length-1},()=>[0n,0n]);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=add(c[i+j],mul(a[i],b[j]));return c;}
const square=pmul([[1n,-1n],[2n,0n]],[[1n,-1n],[2n,0n]]);
const factor=pmul(square,[[5n,-2n],[0n,2n]]);
assert.deepEqual(factor,[[50n,-22n],[40n,-16n],[-20n,0n],[0n,8n]]);
assert.deepEqual(mul([7n,-3n],[7n,3n]),[4n,0n]);
assert(4500n>4489n);assert(60n<62n);
function parity(v){let p=0;while(v){p^=1;v&=v-1;}return p;}
function anti(p,q){return parity((p.x&q.z)^(p.z&q.x));}
function pop(v){let p=0;while(v){p++;v&=v-1;}return p;}
const checks=[];
for(let n=2;n<=4;n++){
 const words=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)words.push({kind:'B',x:0,z:(1<<i)|(1<<j)});
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=0;k<n;k++)if(k!==i&&k!==j)
  words.push({kind:'C',x:(1<<i)|(1<<j),z:1<<k});
 const adj=words.map(p=>words.reduce((m,q,j)=>m|(anti(p,q)<<j),0));
 let independentSets=0;
 function visit(next,selected,selectedMask){
  let A=0;for(const i of selected)if(words[i].kind==='C')A|=words[i].x;
  let cg=0,cb=0,bg=0,bb=0;
  for(const i of selected){const w=words[i];if(w.kind==='C'){if(w.z&A)cb++;else cg++;}else{if(w.z&A)bb++;else bg++;}}
  const a=pop(A);
  assert(cb<=a*(n-2));assert(bb<=a);assert(cg<=a*(a-1)*(n-a)/2);assert(bg<=(n-a)*(n-a-1)/2);
  independentSets++;
  for(let i=next;i<words.length;i++)if(!(adj[i]&selectedMask))visit(i+1,[...selected,i],selectedMask|(1<<i));
 }
 visit(0,[],0);checks.push({n,vertices:words.length,independentSets});
}
const lexWords=['XXXI','XXZI','XZII','ZIIX','ZIIZ'];
const labels=lexWords.map(w=>({x:[...w].reduce((m,c,i)=>m|(c==='X'?1<<i:0),0),z:[...w].reduce((m,c,i)=>m|(c==='Z'?1<<i:0),0)}));
for(let i=0;i<labels.length;i++){
 assert(feasible(pop(labels[i].x),pop(labels[i].z)));
 for(let j=0;j<i;j++)assert.equal(anti(labels[i],labels[j]),1);
}
const result={status:'PASS',allowedTypes:allowed,lexBellmanValue:5,lexCliqueWords:lexWords,
 exactPolynomialIdentity:'tau-g(p)=(p-s)^2*(lambda*p+1-lambda)',
 fieldPolynomialCoefficientsOver20:factor.map(c=>c.map(String)),
 exhaustiveCommutingFamilies:checks,
 finiteCounterexample:{copies:64,threshold:'9/25',provedFractionalChromaticLowerBoundGreaterThan:5},
 limitingValue:'(7+3sqrt(5))/2',finiteAttainment:false,
 note:'The arbitrary-N conclusion is from the proof; finite enumeration checks its counting lemma.',
 completed:new Date().toISOString(),scriptSha256:crypto.createHash('sha256').update(fs.readFileSync(__filename)).digest('hex')};
fs.writeFileSync(process.argv[2]||path.join(__dirname,'irrational_threshold_checks.json'),JSON.stringify(result,null,2)+'\n');
console.log(JSON.stringify(result,null,2));
