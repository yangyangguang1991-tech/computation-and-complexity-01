'use strict';
// Independent certificate checker: dense matrices over Z[zeta_8], not the
// Pauli-path recurrence or floating point optimizer used in discovery.
const fs=require('node:fs'),path=require('node:path');
const assert=(b,msg)=>{if(!b)throw Error(msg);};
const Z=()=>[0n,0n,0n,0n],E=(k=0,v=1n)=>{const a=Z();a[k]=v;return a;};
const add=(a,b)=>a.map((x,i)=>x+b[i]),scale=(a,v)=>a.map(x=>x*v),iszero=a=>a.every(x=>x===0n);
function mul(a,b){const c=Z();for(let i=0;i<4;i++)if(a[i])for(let j=0;j<4;j++)if(b[j]){const k=i+j;c[k%4]+=a[i]*b[j]*(k>=4?-1n:1n);}return c;}
const conj=a=>[a[0],-a[3],-a[2],-a[1]],same=(a,b)=>a.every((x,i)=>x===b[i]);
function identity(d){return Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>i===j?E():Z()));}
function mm(A,B){const d=A.length,C=Array.from({length:d},()=>Array.from({length:d},Z));for(let i=0;i<d;i++)for(let k=0;k<d;k++)if(!iszero(A[i][k]))for(let j=0;j<d;j++)if(!iszero(B[k][j]))C[i][j]=add(C[i][j],mul(A[i][k],B[k][j]));return C;}
const adj=A=>A[0].map((_,j)=>A.map(row=>conj(row[j])));
function kron(A,B){return Array.from({length:A.length*B.length},(_,i)=>Array.from({length:A.length*B.length},(_,j)=>mul(A[Math.floor(i/B.length)][Math.floor(j/B.length)],B[i%B.length][j%B.length])));}
const single=[identity(2),[[Z(),E()],[E(),Z()]],[[E(),Z()],[Z(),E(0,-1n)]],[[Z(),E(2,-1n)],[E(2),Z()]]];
const caches=new Map();function paulis(n){if(caches.has(n))return caches.get(n);const p=Array.from({length:4**n},(_,a)=>{let m=[[E()]];for(let k=0;k<n;k++)m=kron(single[(a>>(2*k))&3],m);return m;});caches.set(n,p);return p;}
function denseProbabilities(axes,n){const d=2**n,ps=paulis(n),D=4**n;let U=identity(d);for(const axis of axes){const P=ps[Math.abs(axis)],sign=axis>0?1n:-1n;const V=P.map((row,i)=>row.map((v,j)=>{const I=i===j?E():Z(),Q=scale(v,sign);return add(add(I,Q),scale(mul(E(3),add(I,scale(Q,-1n))),-1n));}));U=mm(V,U);}
 const norm=4n**BigInt(axes.length),check=mm(U,adj(U));for(let i=0;i<d;i++)for(let j=0;j<d;j++)assert(same(check[i][j],i===j?E(0,norm):Z()),'dense unitarity');
 const prob=Array(D*D),rden=BigInt(d)*norm,den=rden*rden;
 for(let a=0;a<D;a++){const V=mm(mm(U,ps[a]),adj(U));for(let b=0;b<D;b++){let r=Z();for(let i=0;i<d;i++)for(let j=0;j<d;j++)if(!iszero(ps[b][i][j]))r=add(r,mul(ps[b][i][j],V[j][i]));const s=mul(r,r);assert(s[2]===0n&&s[3]===-s[1],'real Qsqrt2 squared trace');prob[b*D+a]=[s[0],s[1]];}}
 return{prob,den,U,unitaryDen:2**axes.length};
}
function B(a,b,n){let s=0;for(let k=0;k<n;k++)s^=(((a>>(2*k))&1)&((b>>(2*k+1))&1))^(((a>>(2*k+1))&1)&((b>>(2*k))&1));return s;}
function rank(vs){const basis=[];for(let v of vs){for(let k=30;k>=0;k--)if(v&(1<<k)){if(basis[k])v^=basis[k];else{basis[k]=v;break;}}}return basis.filter(Boolean).length;}
function permutation(columns,n){assert(columns.length===2*n,'column count');for(let i=0;i<2*n;i++)for(let j=0;j<2*n;j++)assert(B(columns[i],columns[j],n)===B(1<<i,1<<j,n),'symplectic basis');return Array.from({length:4**n},(_,a)=>columns.reduce((s,v,i)=>s^(((a>>i)&1)?v:0),0));}
function nonnegative(a,b){if(a>=0n&&b>=0n)return true;if(a<=0n&&b<=0n)return a===0n&&b===0n;return a>=0n?a*a>=2n*b*b:2n*b*b>=a*a;}
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;};
function reduced(a,b,d){const g=gcd(gcd(a,b),d);return[a/g,b/g,d/g].map(String);}
function classicalFive(){
 const word=[[1,3],[0,1],[0,3],[0,2],[2,3]],rt=[0n,1n,0n,-1n];let O=identity(4);
 for(const[i,j]of word){const G=identity(4).map(row=>row.map(v=>scale(v,2n)));G[i][i]=rt;G[j][j]=rt;G[i][j]=rt;G[j][i]=scale(rt,-1n);O=mm(G,O);}
 const q=32n,orth=mm(O,adj(O));for(let i=0;i<4;i++)for(let j=0;j<4;j++)assert(same(orth[i][j],i===j?E(0,q*q):Z()),'classical orthogonality');
 const minor=(A,I,J)=>add(mul(A[I[0]][J[0]],A[I[1]][J[1]]),scale(mul(A[I[0]][J[1]],A[I[1]][J[0]]),-1n));
 const p=mul(minor(O,[2,3],[1,3]),minor(O,[2,3],[1,3])),n=mul(minor(O,[1,3],[0,3]),minor(O,[1,3],[0,3])),b=mul(O[2][3],O[2][3]),z=mul(O[1][2],O[1][2]),gap=add(add(p,scale(n,-1n)),scale(add(b,z),-q*q));
 assert(gap[2]===0n&&gap[3]===-gap[1],'real classical gap');const exact=reduced(gap[0],gap[1],q**4n);assert(exact.join()==='-5,4,16','classical five-rotation gap');
 const allPerms=a=>a.length?a.flatMap((v,i)=>allPerms(a.filter((_,j)=>i!==j)).map(p=>[v,...p])):[[]],key=a=>a.slice().sort().join();for(const s of allPerms([0,1,2,3])){const value=(key([s[1],s[3]])==='2,3'?1:0)-(key([s[0],s[3]])==='1,3'?1:0)-(s[3]===2?1:0)-(s[2]===1?1:0);assert(value<=0,'four-coordinate inequality');}
 const quantumAxes=[6,5,3,13,14],dense=denseProbabilities(quantumAxes,2),active=[1,2,3,5],O6=identity(6).map(row=>row.map(v=>scale(v,q)));for(let i=0;i<4;i++)for(let j=0;j<4;j++)O6[active[i]][active[j]]=O[i][j];
 const gamma=[1,3,6,14,10],edges=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)edges.push({edge:[i,j],label:j===5?gamma[i]:gamma[i]^gamma[j]});
 for(const a of edges)for(const b of edges){const v=minor(O6,b.edge,a.edge),s=mul(v,v),w=dense.prob[b.label*16+a.label];assert(s[2]===0n&&s[3]===-s[1]&&s[0]*dense.den===w[0]*q**4n&&s[1]*dense.den===w[1]*q**4n,'classical/Pauli probability correspondence');}
 const fixed=Array.from({length:15},(_,j)=>j+1).filter(a=>Array.from({length:16},(_,b)=>dense.prob[b*16+a]).some(v=>v[0]===dense.den&&v[1]===0n));
 return{coordinateRotationWord:word.map(e=>e.map(i=>i+1)),quantumAxes,orthogonalEntriesQsqrt2:O.map(row=>row.map(v=>reduced(v[0],v[1],q))),positiveSubsetEvent:{out:[3,4],in:[2,4]},negativeSubsetEvent:{out:[2,4],in:[1,4]},singletonPenalties:[[3,4],[2,3]],gap:exact,pairedProbabilityChecks:225,nonIdentityPauliImages:fixed};
}
function verify(){const data=JSON.parse(fs.readFileSync(path.join(__dirname,'four_t_exact_certificate.json'),'utf8')),words=[[1,1,2,4],[1,2,1,4],[1,2,2,4],[1,2,3,4],[1,2,4,1],[1,2,4,2],[1,2,4,3],[1,2,4,4],[1,2,4,5],[1,2,4,6],[1,2,4,7]],expected=new Set(words.flatMap(w=>Array.from({length:8},(_,m)=>[1,-1].map(s=>w.join(',')+':'+m+':'+s)).flat())),seen=new Set();let entries=0,terms=0,maxTerms=0;const distinctWeights=new Set();
 for(const r of data.reports){const key=r.word.join(',')+':'+r.gramMask+':'+r.sign;assert(expected.has(key)&&!seen.has(key),'case coverage '+key);seen.add(key);assert(r.n===(r.gramMask===0?3:2),'embedding dimension');assert(rank(r.basis)===3,'basis independence');const gram=B(r.basis[0],r.basis[1],r.n)+2*B(r.basis[0],r.basis[2],r.n)+4*B(r.basis[1],r.basis[2],r.n);assert(gram===r.gramMask,'Gram mask');let dimension=0,dep=-1;for(let j=0;j<4;j++)if(r.word[j]===(1<<dimension))dimension++;else dep=j;assert(dep===r.dependent&&dimension===3,'dependent axis position');const axes=r.word.map((v,j)=>r.basis.reduce((s,b,i)=>s^(((v>>i)&1)?b:0),0)*(j===dep?r.sign:1));assert(axes.join()===r.axes.join(),'signed axis representative');
 const D=4**r.n,mix=Array.from({length:D*D},()=>[0n,0n]);let total=[0n,0n];for(const t of r.mixture){const[a,b,d]=t.weight.map(BigInt);assert(d>0n&&16n%d===0n&&nonnegative(a,b),'exact positive weight');const u=a*(16n/d),v=b*(16n/d),p=permutation(t.symplecticColumns,r.n);distinctWeights.add(u+','+v);for(let j=0;j<D;j++){mix[p[j]*D+j][0]+=u;mix[p[j]*D+j][1]+=v;}total[0]+=u;total[1]+=v;terms++;}assert(total[0]===16n&&total[1]===0n,'weight normalization');maxTerms=Math.max(maxTerms,r.mixture.length);
 const dense=denseProbabilities(axes,r.n);for(let i=0;i<D*D;i++){assert(dense.prob[i][0]*16n===mix[i][0]*dense.den&&dense.prob[i][1]*16n===mix[i][1]*dense.den,'exact mixture entry '+key+' '+i);entries++;}}
 assert(seen.size===176&&expected.size===176,'all 176 signed classes');
 const axes=[3,9,14,2,15],positive=[1,9],negative=[11,10],cover=[[5,1],[8,1],[12,1],[10,2],[6,4],[12,8],[6,12]],dense=denseProbabilities(axes,2);
 // Independently generate all Sp(4,2) elements by transvections.
 const group=[Array.from({length:16},(_,i)=>i)],keys=new Set([group[0].join()]);for(let j=0;j<group.length;j++)for(let a=1;a<16;a++){const p=group[j].map(b=>B(a,b,2)?a^b:b),k=p.join();if(!keys.has(k)){keys.add(k);group.push(p);}}assert(group.length===720,'Sp4 order');let max=-99;for(const p of group){const val=(p[9]===1?1:0)-(p[10]===11?1:0)-cover.reduce((s,[b,a])=>s+(p[a]===b?1:0),0);assert(val<=0,'Clifford inequality');max=Math.max(max,val);}
 for(const[b,a]of cover)assert(dense.prob[b*16+a].every(v=>v===0n),'zero witness penalty');const pos=dense.prob[1*16+9],minus=dense.prob[11*16+10],gap=[pos[0]-minus[0],pos[1]-minus[1]];assert(nonnegative(...gap)&&gap.some(v=>v!==0n),'strict positive separation');const exactGap=reduced(...gap,dense.den);assert(exactGap.join()===['-5','4','32'].join(),'specified gap');
 const rowRelabel=permutation([4,14,5,2],2),colRelabel=permutation([1,2,8,4],2),oldCover=[[4,1],[10,1],[11,1],[3,2],[10,4],[9,8],[9,12]],canonical=a=>a.map(p=>p.join()).sort().join(';');assert(rowRelabel[5]===1&&rowRelabel[6]===11&&colRelabel[5]===9&&colRelabel[6]===10&&canonical(oldCover.map(([b,a])=>[rowRelabel[b],colRelabel[a]]))===canonical(cover),'hand-proof relabeling');
 const nonIdentityPauliImages=Array.from({length:15},(_,j)=>j+1).filter(a=>Array.from({length:16},(_,b)=>dense.prob[b*16+a]).some(v=>v[0]===dense.den&&v[1]===0n));
 return{status:'PASS',method:'Independent dense cyclotomic arithmetic over Z[zeta_8], zeta_8^4=-1; no numerical solver or shared discovery helper',cases:176,twoQubitCases:154,threeQubitCases:22,checkedMixtureEntries:entries,totalMixtureTerms:terms,maxRepresentativeTerms:maxTerms,distinctWeightsOver16:[...distinctWeights].sort(),counterexample:{axes,positive,negative,cover,positiveProbability:reduced(...pos,dense.den),negativeProbability:reduced(...minus,dense.den),gap:exactGap,cliffordPermutations:group.length,cliffordWitnessMaximum:max,unitaryNumerator:dense.U.map(r=>r.map(v=>v.map(String))),unitaryDenominator:dense.unitaryDen,nonIdentityPauliImages},classicalFive:classicalFive(),bounds:{arbitraryAngleRotations:4,TGates:5,piOver4Givens:5,n: 'n>=2; n=1 every unitary is replaceable',supportUpperBound:16},warning:'Threshold refers to exact simultaneous squared-Pauli-transfer replacement for fixed-register unitary circuits. No measurement, postselection, initialized/discarded ancillary registers, computational-hardness claim, or publication-priority certification.'};
}
if(require.main===module){const result=verify();fs.writeFileSync(path.join(__dirname,'t_count_boundary_checks.json'),JSON.stringify(result,null,2));console.log(JSON.stringify({...result,counterexample:{...result.counterexample,unitaryNumerator:'stored in JSON'}}));}
module.exports={verify};
