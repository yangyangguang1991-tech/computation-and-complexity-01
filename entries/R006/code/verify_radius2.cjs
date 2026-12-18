// Independent exact rational first-choice recursion versus the radius-two formula.
// Run: node verify_radius2.cjs
'use strict';
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
function F(a,b=1n){a=BigInt(a);b=BigInt(b);assert(b!==0n);if(b<0n){a=-a;b=-b;}const d=gcd(a,b);return [a/d,b/d];}
const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
const sub=(x,y)=>F(x[0]*y[1]-y[0]*x[1],x[1]*y[1]);
const mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]);
const eq=(x,y)=>x[0]===y[0]&&x[1]===y[1];
const show=x=>`${x[0]}/${x[1]}`;
function tree(ks,l){const adj=[0],inner=[],outer=[],direct=[];function vertex(parent){const v=adj.length;adj.push(1<<parent);adj[parent]|=1<<v;return v;}for(const k of ks){const v=vertex(0);inner.push(v);outer.push(Array.from({length:k},()=>vertex(v)));}for(let i=0;i<l;i++)direct.push(vertex(0));return {adj,inner,outer,direct};}
function exact(T,rate){const memo=new Map([[0,new Map([[0,F(1)]])]]);function go(mask){if(memo.has(mask))return memo.get(mask);const result=new Map();let S=0n;for(let v=0;v<rate.length;v++)if(mask>>v&1)S+=rate[v];for(let v=0;v<rate.length;v++)if(mask>>v&1){const rest=mask&~((1<<v)|T.adj[v]);for(const [I,p] of go(rest)){const J=I|(1<<v),q=mul(F(rate[v],S),p);result.set(J,add(result.get(J)||F(0),q));}}memo.set(mask,result);return result;}return go((1<<rate.length)-1);}
function formula(T,rate){const m=T.inner.length,gamma=rate[0],delta=T.direct.reduce((s,v)=>s+rate[v],0n),a=T.outer.map(vs=>vs.reduce((s,v)=>s+rate[v],0n)),b=T.inner.map(v=>rate[v]),r=a.map((x,i)=>x+b[i]);const out=new Map();let total=F(0);for(let A=0;A<1<<m;A++){let q=F(1),x=delta,I=T.direct.reduce((s,v)=>s|(1<<v),0);for(let i=0;i<m;i++){const on=A>>i&1;q=mul(q,F(on?b[i]:a[i],r[i]));if(on){x+=r[i];I|=1<<T.inner[i];}else for(const v of T.outer[i])I|=1<<v;}if(x===0n)continue;const p=mul(q,F(x,gamma+x));out.set(I,p);total=add(total,p);}let central=1;for(const vs of T.outer)for(const v of vs)central|=1<<v;out.set(central,sub(F(1),total));return out;}
let graphCases=0,formulaChecks=0,probabilityChecks=0,strictMinors=0;
for(let m=0;m<=3;m++)for(let bits=0;bits<1<<m;bits++)for(let l=0;l<=2;l++){const ks=Array.from({length:m},(_,i)=>1+(bits>>i&1)),T=tree(ks,l);graphCases++;for(let seed=0;seed<3;seed++){const rates=T.adj.map((_,v)=>BigInt(1+(7*v+5*seed)%11)),E=exact(T,rates),D=formula(T,rates);assert.equal(E.size,D.size);for(const [I,p] of E){assert(eq(p,D.get(I)),JSON.stringify({ks,l,seed,I,exact:show(p),formula:show(D.get(I))}));probabilityChecks++;}formulaChecks++;if(l>0&&m>=2){const mask=A=>{let I=T.direct.reduce((s,v)=>s|(1<<v),0);for(let i=0;i<m;i++){if(A>>i&1)I|=1<<T.inner[i];else for(const v of T.outer[i])I|=1<<v;}return I;};const left=mul(E.get(mask(0)),E.get(mask(3))),right=mul(E.get(mask(1)),E.get(mask(2)));assert(left[0]*right[1]<right[0]*left[1]);strictMinors++;}}}
let doubleStarChecks=0;
for(let k=1;k<=4;k++)for(let l=1;l<=4;l++){const T=tree([k],l),s=BigInt(k*l),rate=T.adj.map(()=>0n);rate[0]=9n*s;rate[T.inner[0]]=10n*s;for(const v of T.outer[0])rate[v]=14n*BigInt(l);for(const v of T.direct)rate[v]=12n*BigInt(k);const E=exact(T,rate);assert.equal(E.size,3);for(const p of E.values())assert(eq(p,F(1,3)));doubleStarChecks++;}
const iidExamples=[];
for(let m=0;m<=4;m++)for(let l=1;l<=3;l++){const T=tree(Array(m).fill(1),l),rates=T.adj.map(()=>1n),D=formula(T,rates),N=1n<<BigInt(m);for(let A=0;A<1<<m;A++){let size=0,I=T.direct.reduce((s,v)=>s|(1<<v),0);for(let i=0;i<m;i++)if(A>>i&1){size++;I|=1<<T.inner[i];}else I|=1<<T.outer[i][0];assert(eq(D.get(I),F(BigInt(l+2*size),N*BigInt(l+2*size+1))));}iidExamples.push({m,l,matchedKnownIidFormula:true});}
const closure=[];
for(let m=2;m<=6;m++)for(const hasDirect of [false,true]){const N=1n<<BigInt(m),k=1000n,T=tree(Array(m).fill(1),hasDirect?1:0),rates=T.adj.map(()=>1n);if(hasDirect){rates[0]=k;rates[T.direct[0]]=N*k;}else{rates[0]=1n;for(let v=1;v<rates.length;v++)rates[v]=k;}const D=formula(T,rates),target=F(1,hasDirect?N+1n:N);let tv=F(0);for(const p of D.values()){const d=sub(p,target);tv=add(tv,F(d[0]<0n?-d[0]:d[0],2n*d[1]));}const bound=hasDirect?F(m,k*(N+1n)**2n):F(1,2n*k);assert(tv[0]*bound[1]<=bound[0]*tv[1]);closure.push({m,hasDirect,epsilon:'1/1000',tv:show(tv),bound:show(bound)});}
const result={status:'PASS',method:'BigInt rational first-choice recursion independent of clock-pattern formula',graphCases,formulaChecks,probabilityChecks,strictMinors,doubleStarChecks,iidExamples,closure,scope:'Finite checks support but do not replace the all-parameter proof.'};
fs.writeFileSync(path.join(__dirname,'radius2_checks.json'),JSON.stringify(result,null,2));
console.log(JSON.stringify({status:result.status,graphCases,formulaChecks,probabilityChecks,strictMinors,doubleStarChecks,iidFormulaChecks:iidExamples.length,closureChecks:closure.length}));
