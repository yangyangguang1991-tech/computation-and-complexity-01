'use strict';
// Standalone exact symbolic checker.  Only Node.js built-ins; no LP solver,
// floating point tolerances, or imports from the earlier Pauli verifier.
const fs=require('node:fs'),path=require('node:path');
function assert(x,s){if(!x)throw Error(s);}
// Polynomials in c,s with integer coefficients; reduced by s^2=1-c^2.
const mon=(a=0,b=0,v=1n)=>new Map(v?[[a+','+b,BigInt(v)]]:[]);
const zero=()=>new Map(),one=()=>mon();
function add(A,B,scale=1n){const C=new Map(A);for(const[k,v]of B){const x=(C.get(k)||0n)+scale*v;if(x)C.set(k,x);else C.delete(k);}return C;}
function times(A,B){let C=zero();for(const[k,v]of A)for(const[l,w]of B){const[a,b]=k.split(',').map(Number),[d,e]=l.split(',').map(Number);C=add(C,mon(a+d,b+e,v*w));}return C;}
function reduce(A){let C=zero();for(const[k,v]of A){const[a,b]=k.split(',').map(Number),n=Math.floor(b/2);let bin=1n;for(let j=0;j<=n;j++){C=add(C,mon(a+2*j,b%2,v*bin*(j%2?-1n:1n)));if(j<n)bin=bin*BigInt(n-j)/BigInt(j+1);}}return C;}
const eq=(A,B)=>reduce(add(A,B,-1n)).size===0;
function mat(n){return Array.from({length:n},()=>Array.from({length:n},zero));}
function id(n){const A=mat(n);for(let j=0;j<n;j++)A[j][j]=one();return A;}
function mm(A,B){const C=mat(A.length);for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)for(let k=0;k<A.length;k++)C[i][j]=add(C[i][j],times(A[i][k],B[k][j]));return C.map(r=>r.map(reduce));}
function transpose(A){return A[0].map((_,j)=>A.map(r=>r[j]));}
function det(A){if(!A.length)return one();if(A.length===1)return A[0][0];let d=zero();for(let j=0;j<A.length;j++)d=add(d,times(A[0][j],det(A.slice(1).map(r=>r.filter((_,k)=>k!==j)))),j%2?-1n:1n);return reduce(d);}
function subsets(n,k){if(!k)return[[]];const out=[];function rec(a,start){if(a.length===k){out.push(a);return;}for(let i=start;i<n;i++)rec([...a,i],i+1);}rec([],0);return out;}
function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[v,...p])):[[]];}
const key=a=>a.slice().sort((x,y)=>x-y).join(',');
function compound(A,k){const ss=subsets(A.length,k);return ss.map(I=>ss.map(J=>det(I.map(i=>J.map(j=>A[i][j])))));}
function givens(n,i,j){const A=id(n);A[i][i]=mon(1);A[j][j]=mon(1);A[i][j]=mon(0,1);A[j][i]=mon(0,1,-1n);return A;}
function square(A){return A.map(r=>r.map(p=>reduce(times(p,p))));}
function coefficients(A){const a=[];for(const[k,v]of reduce(A)){const[c,s]=k.split(',').map(Number);assert(s===0&&c%2===0,'not a polynomial in x=c^2');a[c/2]=v;}return Array.from({length:a.length||1},(_,i)=>String(a[i]||0n));}
const x=mon(2),y=add(one(),x,-1n),a=times(x,times(y,y)),b=times(times(x,y),add(mon(2,0,2n),one(),-1n)),z=times(times(y,y),add(one(),mon(2,0,2n),-1n));
const base=[times(times(x,x),times(x,x)),times(times(times(x,x),x),y),a,b,a,add(a,a),a,b,z,zero(),a,times(times(times(x,x),x),y),zero(),times(times(x,x),times(y,y))];
const cu=[0,0,-1,1,0,1,-1,0,-1,1,0,0,0,0],cv=[0,0,0,0,-1,1,0,1,-1,0,-1,0,1,0];
function intDet(A){A=A.map(r=>r.map(BigInt));let prev=1n,sign=1n;for(let k=0;k<A.length-1;k++){let p=k;while(p<A.length&&!A[p][k])p++;if(p===A.length)return 0n;if(p!==k){[A[p],A[k]]=[A[k],A[p]];sign=-sign;}const pivot=A[k][k];for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++){const num=A[i][j]*pivot-A[i][k]*A[k][j];assert(num%prev===0n,'Bareiss exact division');A[i][j]=num/prev;}for(let i=k+1;i<A.length;i++)A[i][k]=0n;prev=pivot;}return sign*A.at(-1).at(-1);}
// Rational arithmetic solely for finding an exact full-rank minor.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;};
function rat(a,b=1n){if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return[a/g,b/g];}
const ra=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),rm=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),rn=a=>[-a[0],a[1]],rd=(a,b)=>rat(a[0]*b[1],a[1]*b[0]);
function pivots(A){A=A.map(r=>r.map(v=>rat(BigInt(v))));let row=0;const p=[];for(let j=0;j<A[0].length;j++){let i=row;while(i<A.length&&!A[i][j][0])i++;if(i===A.length)continue;[A[i],A[row]]=[A[row],A[i]];const q=A[row][j];A[row]=A[row].map(v=>rd(v,q));for(i=0;i<A.length;i++)if(i!==row){const q=A[i][j];A[i]=A[i].map((v,k)=>ra(v,rn(rm(q,A[row][k]))));}p.push(j);row++;if(row===A.length)break;}return p;}
function ev(P,num,den){const c=coefficients(P).map(BigInt),degree=c.length-1;let v=0n;for(let i=0;i<c.length;i++)v+=c[i]*num**BigInt(i)*den**BigInt(degree-i);return rat(v,den**BigInt(degree));}
function main(){
 let O=id(4);for(const[i,j]of[[0,3],[1,3],[0,2],[1,2]])O=mm(givens(4,i,j),O);
 const unit=mm(O,transpose(O));for(let i=0;i<4;i++)for(let j=0;j<4;j++)assert(eq(unit[i][j],i===j?one():zero()),'orthogonality');assert(eq(det(O),one()),'determinant');
 const all=perms([0,1,2,3]),allowed=all.filter(p=>p[1]!==0&&p[2]!==3),pair=subsets(4,2),pairIndex=new Map(pair.map((p,i)=>[key(p),i]));assert(allowed.length===14,'face vertices');
 let checks=0;const compoundData=[];
 for(let k=0;k<=4;k++){const ss=subsets(4,k),T=square(compound(O,k));compoundData.push({k,subsets:ss.map(s=>s.map(i=>i+1)),squaredMinors:T.map(r=>r.map(coefficients))});for(let i=0;i<ss.length;i++)for(let j=0;j<ss.length;j++){let p=zero(),u=0,v=0;for(let h=0;h<14;h++)if(key(ss[j].map(q=>allowed[h][q]))===key(ss[i])){p=add(p,base[h]);u+=cu[h];v+=cv[h];}assert(eq(p,T[i][j])&&u===0&&v===0,'formal common mixture at k='+k);checks++;}}
 let sum=zero();for(const p of base)sum=add(sum,p);assert(eq(sum,one())&&cu.reduce((a,b)=>a+b,0)===0&&cv.reduce((a,b)=>a+b,0)===0,'normalization');
 const A=Array.from({length:36},(_,e)=>allowed.map(p=>pairIndex.get(key(pair[e%6].map(j=>p[j])))===Math.floor(e/6)?1:0));
 const cols=pivots(A),rows=pivots(A[0].map((_,j)=>A.map(r=>r[j]))),minor=rows.map(i=>cols.map(j=>A[i][j]));assert(cols.length===12&&rows.length===12,'face rank');const minorDet=intDet(minor);assert(minorDet!==0n,'rank certificate');
 // Verify two global, not merely face-restricted, inequalities for all 24 permutations.
 const event=(p,I,J)=>key(J.map(j=>p[j]))===key(I)?1:0;let max1=-99,max2=-99;
 for(const p of all){const penalty=(p[1]===0?1:0)+(p[2]===3?1:0),d1=event(p,[0,1],[0,1])-event(p,[1,3],[1,3])-penalty,d2=event(p,[0,2],[1,3])-event(p,[2,3],[0,1])-penalty;max1=Math.max(max1,d1);max2=Math.max(max2,d2);assert(d1<=0&&d2<=0,'permutation inequality');}
 const T=square(compound(O,2)),M=square(O),at=(I,J)=>T[pairIndex.get(key(I))][pairIndex.get(key(J))];
 const d1=add(at([0,1],[0,1]),at([1,3],[1,3]),-1n),d2=add(at([0,2],[1,3]),at([2,3],[0,1]),-1n);
 assert(eq(M[0][1],zero())&&eq(M[3][2],zero()),'zero singleton probabilities');
 const expect1=times(times(add(mon(2,0,2n),one(),-1n),add(x,one(),-1n)),add(mon(2,0,3n),one(),-1n));
 const expect2=times(times(y,y),add(mon(2,0,2n),one(),-1n));assert(eq(d1,expect1)&&eq(d2,expect2),'witness polynomials');
 // Explicit nonnegative solution: u=v=x(1-x)(1-2x) for 0<=x<=1/3;
 // u=v=0 at x=1/2 and x=1. Symbolic identities above hold at every x.
 const rationalCases=[];for(const[n,d]of[[0n,1n],[1n,4n],[1n,3n],[1n,2n],[1n,1n]]){const L=n*3n<=d?ev(times(times(x,y),add(one(),mon(2,0,2n),-1n)),n,d):rat(0n);const weights=base.map((p,i)=>ra(ev(p,n,d),rm(rat(BigInt(cu[i]+cv[i])),L)));assert(weights.every(w=>w[0]>=0n),'positive explicit weights');rationalCases.push({x:n+'/'+d,weights:weights.map(w=>w[0]+'/'+w[1])});}
 // Dense-independent phase table from explicit 2x2 integer Pauli matrices.
 const cmul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],cadd=(a,b)=>[a[0]+b[0],a[1]+b[1]];
 const I=[[1,0],[0,0],[0,0],[1,0]],X=[[0,0],[1,0],[1,0],[0,0]],Z=[[1,0],[0,0],[0,0],[-1,0]],Y=[[0,0],[0,-1],[0,1],[0,0]],single=[I,X,Z,Y];
 const denseP=Array.from({length:16},(_,p)=>Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>cmul(single[p%4][(i%2)*2+j%2],single[Math.floor(p/4)][Math.floor(i/2)*2+Math.floor(j/2)]))));
 function denseMul(A,B){return A.map((r,i)=>r.map((_,j)=>{let z=[0,0];for(let k=0;k<4;k++)z=cadd(z,cmul(A[i][k],B[k][j]));return z;}));}
 function phase(p,q){const C=denseMul(denseP[p],denseP[q]),R=denseP[p^q];for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(R[i][j][0]||R[i][j][1])return cmul(C[i][j],[R[i][j][0],-R[i][j][1]]);throw Error('zero Pauli');}
 const gamma=[1,3,6,14,10],edges=subsets(6,2),basis=edges.map(([i,j])=>{if(j===5)return{edge:[i+1,6],label:gamma[i],sign:1};const ph=phase(gamma[i],gamma[j]);assert(ph[0]===0&&Math.abs(ph[1])===1,'gamma anticommutation');return{edge:[i+1,j+1],label:gamma[i]^gamma[j],sign:ph[1]};});assert(new Set(basis.map(b=>b.label)).size===15,'Pauli-bivector bijection');
 let generatorChecks=0;
 for(let e=0;e<15;e++){const C=compound(givens(6,...edges[e]),2),a=basis[e];for(let j=0;j<15;j++){const b=basis[j],ph=phase(a.label,b.label),out=Array.from({length:15},zero);if(ph[1]===0)out[j]=one();else{out[j]=mon(1);const q=basis.findIndex(t=>t.label===(a.label^b.label));out[q]=mon(0,1,BigInt(-ph[1]*a.sign*b.sign*basis[q].sign));}for(let i=0;i<15;i++){assert(eq(C[i][j],out[i]),'Spin(6) generator identity');generatorChecks++;}}}
 // The four axes correspond to G26, G36, G24, G34 (one-based).
 const axes=[3,6,13,8],edgeWord=[[1,5],[2,5],[1,3],[2,3]];let O6=id(6);for(let t=0;t<4;t++){const b=basis.find(b=>b.edge[0]===edgeWord[t][0]+1&&b.edge[1]===edgeWord[t][1]+1);assert(b.label===axes[t]&&b.sign===1,'four-axis lift');O6=mm(givens(6,...edgeWord[t]),O6);}
 const active=[1,2,3,5];for(let i=0;i<4;i++)for(let j=0;j<4;j++)assert(eq(O6[active[i]][active[j]],O[i][j]),'active block identity');
 const group=perms([0,1,2,3,4,5]),edgeIndex=new Map(edges.map((e,i)=>[key(e),i])),symp=(p,q)=>phase(p,q)[1]!==0;let groupChecks=0;
 for(const p of group){const H=Array(16).fill(0);for(let j=0;j<15;j++)H[basis[j].label]=basis[edgeIndex.get(key(edges[j].map(i=>p[i])))].label;for(let a=0;a<16;a++)for(let b=0;b<16;b++){assert(H[a^b]===(H[a]^H[b]),'linearity of S6 action');assert(symp(a,b)===symp(H[a],H[b]),'symplectic S6 action');groupChecks++;}}
 return{status:'PASS',arithmetic:'Exact integer polynomials modulo s^2+c^2=1, BigInt rational elimination, independent dense integer Pauli products',commonMixtureCriterion:'x in [0,1/3] union {1/2,1}, x=cos(2 theta)^2',minimalRotations:{Givens:'4 for m>=4 and 2<=k<=m-2; at most 3 always permits one common distribution for every compound size',Pauli:'4 for n>=2; lower bound proved in spreading and classical correspondence independently checked here'},O:O.map(r=>r.map(p=>[...p].map(([k,v])=>[k,String(v)]))),polynomialChecks:checks,allowedPermutations:allowed.map(p=>p.map(i=>i+1)),weightBase:base.map(coefficients),weightCoefficientsU:cu,weightCoefficientsV:cv,rankCertificate:{rank:12,rows,columns:cols,determinant:String(minorDet)},permutationWitnesses:{permutations:24,max1,max2,first:coefficients(d1),second:coefficients(d2),firstAt9over25:ev(d1,9n,25n).map(String),secondAt16over25:ev(d2,16n,25n).map(String)},rationalCases,compoundData,basis,spinGeneratorChecks:generatorChecks,sixPointPermutations:group.length,groupChecks,limits:'The existence of compound-matrix counterexamples is prior work by Drury (1992); no claim of publication priority for the threshold or this family is certified by this computation.'};
}
if(require.main===module){const r=main();fs.writeFileSync(path.join(__dirname,'compound_rotation_boundary_certificate.json'),JSON.stringify(r,null,2));console.log(JSON.stringify({status:r.status,commonMixtureCriterion:r.commonMixtureCriterion,polynomialChecks:r.polynomialChecks,rankCertificate:r.rankCertificate,permutationWitnesses:r.permutationWitnesses,spinGeneratorChecks:r.spinGeneratorChecks,groupChecks:r.groupChecks}));}
module.exports={main};
