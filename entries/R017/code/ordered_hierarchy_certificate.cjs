'use strict';
// Explicit rational N-membership DAG and split proofs. Uses no optimizer.
const fs=require('node:fs');
const need=(b,m)=>{if(!b)throw Error(m);};
function graph(d,s,t){
  need([d,s,t].every(Number.isSafeInteger)&&d>=0&&s>=1&&t>=1,'Require integer d>=0 and s,t>=1');
  const vertices=[],components=[],types=[],componentOf=[],left=[],right=[],triples=[];
  function component(names,kinds){const c=components.length,a=[];for(let j=0;j<names.length;j++){a.push(vertices.length);vertices.push(names[j]);types.push(kinds[j]);componentOf.push(c);}components.push(a);return a;}
  for(let j=1;j<=s;j++)left.push(component(['A'+j],['core'])[0]);
  for(let j=1;j<=t;j++)right.push(component(['B'+j],['core'])[0]);
  for(let i=1;i<=d;i++)triples.push(component(['H'+i,'L'+i,'R'+i],['hub','wing','wing']));
  const edges=[],seen=new Set(),edge=(a,b)=>{if(a>b)[a,b]=[b,a];const k=a+','+b;if(!seen.has(k)){seen.add(k);edges.push([a,b]);}};
  const core=[...left,...right];for(let i=0;i<core.length;i++)for(let j=i+1;j<core.length;j++)edge(core[i],core[j]);
  for(let i=0;i<d;i++){const[h,l,r]=triples[i];edge(h,l);edge(h,r);for(const v of left)edge(v,l);for(const v of right)edge(v,r);for(let j=i+1;j<d;j++)edge(r,triples[j][1]);}
  edges.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);return{vertices,edges,components,types,componentOf,left,right,triples};
}
function upper(g,operator){
  const nodes=[],memo=new Map(),sorted=a=>[...a].sort((x,y)=>x-y);
  function add(vertices,bound,rule,extra={}){const v=sorted(vertices),id=v.join('.')||'empty';if(memo.has(id))return memo.get(id);let level=0;if(rule==='clique-psd')level=1;if(rule==='split')level=1+Math.max(0,...extra.zero.map(x=>x.level),...extra.one.map(x=>x.level));const z={id,vertices:v,bound,level,rule,...extra};if(rule==='split'){z.zero=z.zero.map(x=>x.id);z.one=z.one.map(x=>x.id);}nodes.push(z);memo.set(id,z);return z;}
  function clique(v){const key=sorted(v).join('.')||'empty';if(memo.has(key))return memo.get(key);if(v.length<=1)return add(v,v.length,'box');if(v.length===2)return add(v,1,'edge');if(operator==='N+')return add(v,1,'clique-psd');return add(v,1,'split',{pivot:v[0],zero:[clique(v.slice(1))],one:[]});}
  function go(a,b,tr){const v=[...a,...b,...tr.flat()],key=sorted(v).join('.');if(memo.has(key))return memo.get(key);if(!tr.length)return clique(v);const[h,l,r]=tr[0],tail=tr.slice(1);return add(v,tr.length+1,'split',{pivot:h,zero:[clique([...a,l]),go([r],b,tail)],one:[go(a,b,tail)]});}
  const root=go(g.left,g.right,g.triples);return{operator,root:root.id,nodes};
}
function lower(g){
  const count=g.components.length;if(count===2)return null;
  const nodes=[],memo=new Map(),sorted=a=>[...a].sort((x,y)=>x-y);
  function go(active){const id=active.join('.');if(memo.has(id))return memo.get(id);const level=active.length-3,k=active.length-1,v=sorted(active.flatMap(i=>g.components[i])),num=v.map(x=>g.types[x]==='hub'?k-1:1),z={id,vertices:v,level,denominator:String(k),numerators:num.map(String)};memo.set(id,z);
    if(level>0){const M=Array.from({length:v.length+1},()=>Array(v.length+1).fill(0));M[0][0]=k;for(let i=0;i<v.length;i++){M[0][i+1]=M[i+1][0]=M[i+1][i+1]=num[i];for(let j=0;j<i;j++){const a=v[i],b=v[j],ah=g.types[a]==='hub',bh=g.types[b]==='hub';let value;if(g.componentOf[a]===g.componentOf[b])value=ah||bh?0:1;else value=ah&&bh?k-2:ah||bh?1:0;M[i+1][j+1]=M[j+1][i+1]=value;}}
      z.matrixNumerators=M.map(row=>row.map(String));z.columns=[];
      for(const vertex of v){const c=g.componentOf[vertex],part=g.components[c],isTriple=part.length===3,child=go(active.filter(x=>x!==c)),stable=sorted([...active.filter(x=>x!==c).flatMap(x=>g.components[x].filter(y=>g.types[y]==='hub')),...(isTriple?part.slice(1):part)]),face={kind:'face',child:child.id,ones:isTriple?[part[0]]:[]},integral={kind:'stable',selected:stable};z.columns.push(g.types[vertex]==='hub'?{one:face,zero:integral}:{one:integral,zero:face});}
    }
    nodes.push(z);return z;
  }
  const root=go(Array.from({length:count},(_,i)=>i));return{operator:'N',root:root.id,nodes};
}
function certificate({d,s=1,t=1}){
  need(Number.isSafeInteger(d)&&Number.isSafeInteger(s)&&Number.isSafeInteger(t)&&d>=0&&s>=1&&t>=1&&d+s+t<=11,'Full DAG generator requires d>=0, s,t>=1 and d+s+t<=11 (certificate size is exponential)');
  const g=graph(d,s,t);return{schema:'ordered-hierarchy-v1',parameters:{d,s,t},graph:{vertices:g.vertices,edges:g.edges},attainingIndependentSet:[g.left[0],...g.triples.map(x=>x[0])].sort((a,b)=>a-b),uniformBound:d+1,upper:[upper(g,'N0'),upper(g,'N+')],lower:lower(g),scope:'Exact machine checks certify the uniform inequality upper bounds and the N/N0 lower bound. Entire-polytope upper bounds use the full STAB theorem in the accompanying report. The general N+ lower bound is attributed to Au--Tuncel, not established by this N certificate.'};
}
if(require.main===module){try{const a=process.argv.slice(2),i=a.indexOf('--out');let out;if(i>=0){out=a[i+1];need(out,'Missing output file');a.splice(i,2);}need(a.length===1,'Usage: node ordered_hierarchy_certificate.cjs input.json [--out certificate.json]');const z=JSON.stringify(certificate(JSON.parse(fs.readFileSync(a[0],'utf8'))),null,2);if(out)fs.writeFileSync(out,z,'utf8');else console.log(z);}catch(e){console.error(e.message);process.exitCode=1;}}
module.exports={graph,upper,certificate};
