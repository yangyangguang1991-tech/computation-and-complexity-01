'use strict';
const fs=require('node:fs'), path=require('node:path'), crypto=require('node:crypto'),assert=require('node:assert/strict');
const dir=process.argv[2]||path.join(__dirname,'graph-data');
const h=x=>crypto.createHash('sha256').update(x).digest('hex');
function decode(code) {
  assert.ok([...code].every(c=>c.charCodeAt(0)>=63 && c.charCodeAt(0)<=126),'graph6 ASCII alphabet');
  const n=code.charCodeAt(0)-63, m=n*(n-1)/2;
  assert.equal(code.length,1+Math.ceil(m/6),code);
  const bits=[...code.slice(1)].map(c=>(c.charCodeAt(0)-63).toString(2).padStart(6,'0')).join('');
  assert.ok(/^0*$/.test(bits.slice(m)));
  const adj=Array(n).fill(0);
  let k=0;
  for(let j=1;j<n;j++)for(let i=0;i<j;i++)if(bits[k++]==='1'){adj[i]|=1<<j;adj[j]|=1<<i;}
  return adj;
}
function solve(adj) {
  const n=adj.length, full=(1<<n)-1,C=Array(n).fill(0),counts=Array(n+1).fill(0);
  function visit(v,used) {
    if(v===n){counts[used]++;return;}
    const bit=1<<v;
    for(let c=0;c<=used;c++){
      if(C[c]&adj[v])continue;
      C[c]|=bit;visit(v+1,Math.max(used,c+1));C[c]^=bit;
    }
  }
  visit(0,0);
  const ind=Array(full+1).fill(false),dp=Array(full+1).fill(100);
  dp[0]=0;ind[0]=true;
  for(let mask=1;mask<=full;mask++){
    const bit=mask&-mask,v=31-Math.clz32(bit),rem=mask^bit;
    ind[mask]=ind[rem]&&!(adj[v]&rem);
    for(let t=mask;t;t=(t-1)&mask)if((t&bit)&&ind[t]) dp[mask]=Math.min(dp[mask],1+dp[mask^t]);
  }
  const chi=counts.findIndex(n=>n>0); assert.equal(chi,dp[full]);
  return {chi,partitions:counts};
}
const result={commit:fs.readFileSync(path.join(dir,'commit.txt'),'utf8').trim(),files:{},orders:{},printed:{}};
function read(n){const b=fs.readFileSync(path.join(dir,n));result.files[n]=h(b);return b.toString('utf8');}
for(const n of [8,9]){
 const lines=read('test'+n+'.txt').trim().split(/\r?\n/);
 const hard=JSON.parse(read('ndelta'+n+'_3_hard.txt')).map(row=>row[0]-1);
 const refs=read('newres'+n+'.txt').trim().split(/\r?\n/).map(l=>{const comma=l.indexOf(',');return l.slice(1,comma);});
 const records=lines.map((l,i)=>{
  const [_,s]=l.match(/^\['([^']+)',/);const code=s.replaceAll('\\\\','\\');const adj=decode(code);assert.equal(n,adj.length);
  const paulis=JSON.parse(l.slice(l.indexOf('[['),-1));assert.equal(paulis.length,n);
  const sym=paulis.map((p,u)=>paulis.reduce((mask,q,v)=>mask|(p.reduce((odd,x,j)=>odd^Number(x!==0&&q[j]!==0&&x!==q[j]),0)<<v),0));
  const row=solve(adj);assert.deepEqual(row,solve(sym),code+' Pauli representation');return {row:i+1,code,...row};
 });assert.equal(records.length,n===8?18:1419);assert.equal(hard.length,n===8?9:295);assert.equal(refs.length,hard.length);
 const marked=hard.map((index,i)=>{const row=records[index];assert.equal(row.code,refs[i]);return row;});
 function hist(items){const h={};for(const r of items)h[r.chi]=(h[r.chi]||0)+1;return h;}
 result.orders[n]={count:records.length,hard:marked.length,chi:hist(records),hardChi:hist(marked),threeColorable:records.filter(r=>r.chi<=3)};
 if(n===9){
    result.printed.examples=records.filter(r=>['HUzrv~}','HCrUqz~'].includes(r.code));result.printed.near=fs.readFileSync(path.join(dir,'newres9.txt'),'utf8').split(/\r?\n/).filter(l=>l.startsWith('[HCQf') && l.includes('0.2988311453') && l.includes('0.2991193922'));
    result.printed.recovered=records.filter(r=>result.printed.near.some(l=>l.startsWith('['+r.code+',')));
 }
 result.orders[n].rowSummary=records.map(r=>({row:r.row,code:r.code,chi:r.chi,properThreePartitions:r.partitions.slice(0,4).reduce((s,k)=>s+k,0)}));
}
console.log(JSON.stringify(result,null,2));
