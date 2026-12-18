// Exact finite checks, independent of the cotree distribution proof.
// Run: node verify_cographs.cjs
const fs = require('fs');
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a<0n?-a:a}
class Q{
 constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);this.a=a/g;this.b=b/g}
 add(q){return new Q(this.a*q.b+q.a*this.b,this.b*q.b)}
 mul(q){return new Q(this.a*q.a,this.b*q.b)}
 div(q){return new Q(this.a*q.b,this.b*q.a)}
 eq(q){return this.a===q.a&&this.b===q.b}
 toString(){return this.b===1n?`${this.a}`:`${this.a}/${this.b}`}
}
const one=new Q(1),zero=new Q(0);
const bitcount=x=>{let c=0;while(x){x&=x-1;c++}return c};
const vertices=mask=>{const vs=[];for(let i=0;mask;mask>>>=1,i++)if(mask&1)vs.push(i);return vs};
function components(mask,adj,complement){
 let todo=mask,cs=[];
 while(todo){let seen=todo&-todo,front=seen;todo^=seen;
  while(front){const b=front&-front,v=31-Math.clz32(b);front^=b;
   const ns=(complement?(mask&~adj[v]&~b):adj[v])&todo;
   seen|=ns;front|=ns;todo&=~ns;
  }cs.push(seen);
 }return cs;
}
function cotree(mask,adj){
 if(!(mask&(mask-1)))return {kind:'leaf',mask,n:1,m:1n,v:31-Math.clz32(mask)};
 let cs=components(mask,adj,false),kind='union';
 if(cs.length===1){cs=components(mask,adj,true);kind='join';if(cs.length===1)return null}
 const children=cs.map(c=>cotree(c,adj));if(children.some(c=>!c))return null;
 const m=kind==='union'?children.reduce((p,c)=>p*c.m,1n):children.reduce((p,c)=>p+c.m,0n);
 return {kind,mask,n:bitcount(mask),m,children};
}
function criterion(t){
 if(t.kind==='leaf')return true;
 if(!t.children.every(criterion))return false;
 return t.kind==='union'||t.children.every(c=>BigInt(c.n)*t.children[0].m===BigInt(t.children[0].n)*c.m);
}
function partition(t,z){
 if(t.kind==='leaf')return t.Z=z[t.v];
 t.children.forEach(c=>partition(c,z));
 return t.Z=t.kind==='union'?t.children.reduce((p,c)=>p*c.Z,1n):t.children.reduce((p,c)=>p+c.Z,0n);
}
function allocate(t,total,weights){
 if(t.kind==='leaf'){weights[t.v]=total;return}
 for(const c of t.children)allocate(c,total.mul(t.kind==='join'?new Q(c.Z,t.Z):new Q(1,t.children.length)),weights);
}
function law(mask,adj,weights,memo=new Map()){
 if(!mask)return new Map([[0,one]]);
 if(memo.has(mask))return memo.get(mask);
 const vs=vertices(mask),total=vs.reduce((s,v)=>s.add(weights[v]),zero),out=new Map();
 for(const v of vs){const p=weights[v].div(total),rest=mask&~((1<<v)|adj[v]);
  for(const [s,q] of law(rest,adj,weights,memo)){const key=s|(1<<v);out.set(key,(out.get(key)||zero).add(p.mul(q)))}
 }memo.set(mask,out);return out;
}
function bruteMIS(mask,adj){const ans=[];for(let s=1;s<=mask;s++){
 let independent=true,covered=s;for(const v of vertices(s)){if(adj[v]&s){independent=false;break}covered|=adj[v]}
 if(independent&&covered===mask)ans.push(s);
 }return ans;
}
function verify(adj,t){
 const n=adj.length,mask=(1<<n)-1,mis=bruteMIS(mask,adj);
 if(BigInt(mis.length)!==t.m)throw Error('count');
 const original=law(mask,adj,Array(n).fill(one)),isUniform=[...original.values()].every(q=>q.eq(new Q(1,t.m)));
 if(isUniform!==criterion(t))throw Error('criterion');
 for(const z of [Array(n).fill(1n),Array.from({length:n},(_,i)=>BigInt(i+1))]){
  partition(t,z);const w=[];allocate(t,one,w);const dist=law(mask,adj,w);
  let total=zero;
  for(const s of mis){const product=vertices(s).reduce((p,v)=>p*z[v],1n),expected=new Q(product,t.Z);
   if(!dist.has(s)||!dist.get(s).eq(expected))throw Error('weighted law');total=total.add(dist.get(s));
  }if(dist.size!==mis.length||!total.eq(one))throw Error('support');
 }
 return isUniform;
}
const rows=[];
for(let n=1;n<=6;n++){
 const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 let cographs=0,uniform=0;
 for(let code=0;code<2**edges.length;code++){
  const adj=Array(n).fill(0);edges.forEach(([i,j],k)=>{if(code&(1<<k)){adj[i]|=1<<j;adj[j]|=1<<i}});
  const t=cotree((1<<n)-1,adj);if(!t)continue;cographs++;uniform+=verify(adj,t)?1:0;
 }const row={n,labeledGraphs:2**edges.length,cographs,uniform,weightedTests:2*cographs};rows.push(row);console.log(row);
}
const result={status:'PASS',scope:'All labeled simple cographs with 1 through 6 vertices; exact BigInt rational arithmetic. Tests uniform-law iff criterion and two target activity vectors per graph.',rows};
fs.writeFileSync(require('path').join(__dirname,'cograph_checks.json'),JSON.stringify(result,null,2));
