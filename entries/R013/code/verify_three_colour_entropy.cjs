'use strict';
// Independently constructs dense tensor matrices and exhausts all finite graph assignments.
// It does not import the floating-point search or certify the external ABT theorem.
const fs=require('node:fs'),path=require('node:path');
const need=(v,m)=>{if(!v)throw Error(m);};
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],conj=a=>[a[0],-a[1]],eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const axes={I:[[[1n,0n],[0n,0n]],[[0n,0n],[1n,0n]]],X:[[[0n,0n],[1n,0n]],[[1n,0n],[0n,0n]]],Y:[[[0n,0n],[0n,-1n]],[[0n,1n],[0n,0n]]],Z:[[[1n,0n],[0n,0n]],[[0n,0n],[-1n,0n]]]};
function kron(A,B){return Array.from({length:A.length*B.length},(_,i)=>Array.from({length:A.length*B.length},(_,j)=>mul(A[Math.floor(i/B.length)][Math.floor(j/B.length)],B[i%B.length][j%B.length])));}
function pauli(word){need(typeof word==='string'&&/^[IXYZ]{3}$/.test(word),'Pauli word');return[...word].reverse().reduce((a,x)=>kron(a,axes[x]),[[[1n,0n]]]);}
function matmul(A,B){return A.map((row,i)=>row.map((_,j)=>A.reduce((s,__,k)=>add(s,mul(A[i][k],B[k][j])),[0n,0n])));}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
function frac(a,b){const d=gcd(a,b);return`${a/d}/${b/d}`;}
function verify(file=path.join(__dirname,'three_colour_entropy_certificate.json')){
 const c=JSON.parse(fs.readFileSync(file,'utf8')),G=c.graph,Q=c.quantum,n=G.vertices;
 need(n===8,'Graph vertex count');const A=Array.from({length:n},()=>Array(n).fill(0));
 for(const e of G.edges){need(e.length===2,'Edge shape');const[i,j]=e;need(Number.isInteger(i)&&Number.isInteger(j)&&i>=0&&i<j&&j<n&&!A[i][j],'Invalid or duplicate edge');A[i][j]=A[j][i]=1;}
 const fixed=[[0,3],[0,4],[0,5],[0,6],[1,4],[1,5],[1,7],[2,5],[2,6],[2,7],[3,6],[3,7],[4,6],[5,7],[6,7]];
 need(G.edges.length===fixed.length&&fixed.every(([i,j])=>A[i][j]),'Wrong G8 edge data');
 need(JSON.stringify(G.weights)==='[1,1,1,1,1,1,2,2]','Wrong weights');const w=G.weights.map(BigInt),sets=[];let alpha=0n;
 for(let mask=0;mask<1<<n;mask++){const vs=Array.from({length:n},(_,i)=>i).filter(i=>(mask>>i)&1);if(vs.some(i=>vs.some(j=>A[i][j])))continue;const v=vs.reduce((v,i)=>v+w[i],0n);if(v>alpha)alpha=v;sets.push(vs);}
 need(alpha===3n&&G.expectedWeightedAlpha===3,'Weighted independent-set maximum');
 const maximal=sets.filter(v=>!Array.from({length:n},(_,i)=>i).some(i=>!v.includes(i)&&v.every(j=>!A[i][j]))),canonical=xs=>xs.map(v=>v.slice().sort((a,b)=>a-b).join(',')).sort().join(';');
 need(canonical(maximal)===canonical(G.maximalIndependentSets),'Maximal independent-set list');need(maximal.every(v=>v.reduce((x,i)=>x+w[i],0n)===3n),'Maximal sets do not saturate');
 let partitionCount=0;
 function checkPartitions(records,parts,expected){need(records.length===expected.length,'Missing partition types');records.forEach((r,k)=>{need(r.cliques===expected[k]&&r.independentSets===parts-r.cliques&&r.classes.length===parts,'Partition metadata');need(r.classes.flat().sort((a,b)=>a-b).join(',')==='0,1,2,3,4,5,6,7','Partition coverage');for(let p=0;p<parts;p++)for(const i of r.classes[p])for(const j of r.classes[p])if(i!==j)need(A[i][j]===Number(p<r.cliques),'Invalid clique/independent partition');partitionCount++;});}
 checkPartitions(G.threePartPartitions,3,[1,2,3]);checkPartitions(G.fourPartPartitions,4,[0,1,2,3,4]);
 let threeColourings=0;for(let code=0;code<3**n;code++){let x=code;const colors=[];for(let i=0;i<n;i++){colors.push(x%3);x=Math.floor(x/3);}if(G.edges.every(([i,j])=>colors[i]!==colors[j]))threeColourings++;}need(threeColourings===0,'G8 unexpectedly three-colourable');
 need(Q.paulis.length===n&&Q.integerState.length===8,'Quantum dimensions');const Ms=Q.paulis.map(pauli),v=Q.integerState.map(a=>{need(a.length===2&&a.every(Number.isSafeInteger),'Gaussian integer state');return a.map(BigInt);}),d=8;
 for(const M of Ms){const square=matmul(M,M);for(let i=0;i<d;i++)for(let j=0;j<d;j++){need(eq(M[i][j],conj(M[j][i])),'Non-Hermitian Pauli');need(eq(square[i][j],[i===j?1n:0n,0n]),'Pauli involution');}}
 let pairs=0;for(let a=0;a<n;a++)for(let b=0;b<n;b++){const AB=matmul(Ms[a],Ms[b]),BA=matmul(Ms[b],Ms[a]),s=A[a][b]?-1n:1n;for(let i=0;i<d;i++)for(let j=0;j<d;j++)need(eq(AB[i][j],[s*BA[i][j][0],s*BA[i][j][1]]),'Pauli commutation graph mismatch');pairs++;}
 const norm=v.reduce((s,z)=>s+z[0]**2n+z[1]**2n,0n);need(norm>0n,'Zero state');const e=Ms.map(M=>{let z=[0n,0n];for(let i=0;i<d;i++)for(let j=0;j<d;j++)z=add(z,mul(conj(v[i]),mul(M[i][j],v[j])));need(z[1]===0n,'Complex expectation');return z[0];}),numer=e.reduce((s,x,i)=>s+w[i]*x*x,0n),den=norm*norm,gap=numer-alpha*den;
 need(gap>0n,'Quantum witness does not strictly violate the weighted independent-set bound');
 need(String(norm)===Q.expectedNormSquared&&JSON.stringify(e.map(String))===JSON.stringify(Q.expectedExpectationNumerators),'Recorded quantum integer values mismatch');need(frac(numer,den)===Q.expectedWeightedSquaredSum&&frac(gap,den)===Q.expectedGap,'Recorded quantum fractions mismatch');
 return{status:'PASS',arithmetic:'Dense complex tensor matrices over Gaussian BigInt integers; graph search uses exhaustive finite assignments',graph:{vertices:n,edges:G.edges.length,subsetsChecked:1<<n,independentSets:sets.length,maximalIndependentSets:maximal.length,weightedAlpha:String(alpha),partitionsChecked:partitionCount,threeColourAssignmentsChecked:3**n,properThreeColourings:threeColourings},quantum:{paulis:Q.paulis,normSquared:String(norm),expectationNumerators:e.map(String),weightedSquaredSum:frac(numer,den),gap:frac(gap,den),commutationPairsChecked:pairs},scope:'Checks only the finite witness and graph partitions. The entropy equivalence additionally requires the analytic hereditary argument and the attributed ABT theorem. It does not solve the universal three-colour conjecture or establish novelty.'};
}
if(require.main===module){const result=verify(process.argv[2]?path.resolve(process.argv[2]):undefined);if(!process.argv[2])fs.writeFileSync(path.join(__dirname,'three_colour_entropy_checks.json'),JSON.stringify(result,null,2));console.log(JSON.stringify(result));}
module.exports={verify};
