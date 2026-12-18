// Exact symplectic certificate for a general chain construction.
// The CNOT count is an upper bound, not a minimality claim for n>=5.
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const permutations=[[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]];
const inversePermutation=[0,1,2,4,3,5];
function parity(x){x^=x>>>16;x^=x>>>8;x^=x>>>4;return(0x6996>>>(x&15))&1;}
function apply(v,n,op){const mask=(1<<n)-1;if(op.type==='R'){
 let p=0;for(const [site,axis] of op.factors)p|=(axis&1)<<site|(axis>>>1)<<(n+site);
 return parity(((v&mask)&(p>>>n))^((v>>>n)&(p&mask)))?v^p:v;
 }let result=v;for(const [site,code] of op.frames){const a=((result>>>site)&1)+2*((result>>>(n+site))&1),b=a?permutations[code][a-1]:0;result=(result&~((1<<site)|(1<<(n+site))))|((b&1)<<site)|((b>>>1)<<(n+site));}return result;}
const R=(a,A,b,B,sign=1)=>({type:'R',factors:[[a,A],[b,B]],sign});
const L=frames=>({type:'L',frames});
function invert(ops){return ops.slice().reverse().map(op=>op.type==='R'?{...op,sign:-op.sign}:L(op.frames.map(([i,c])=>[i,inversePermutation[c]])));}
// Local-frame code gives images of (X,Z,Y), ignoring signs; any realizing
// one-qubit Clifford works. Remaining Pauli differences do not affect score.
const base=[L([[0,1],[1,4],[2,1]]),R(0,1,1,1),R(1,2,2,1),R(0,2,1,1),R(1,3,2,2),R(0,1,1,1),L([[0,4],[1,3],[2,1]])];
const baseEven=[L([[0,0],[1,3],[2,1],[3,0]]),R(0,1,1,3),R(2,1,3,3),R(1,1,2,3),R(2,2,3,2),R(0,3,1,3),R(1,2,2,1),R(0,2,1,1),R(2,2,3,1),L([[0,3],[1,2],[2,4],[3,3]])];
function growW(endpoint){const a=endpoint,b=a+1,c=a+2;return[R(a,1,b,1),R(b,2,c,1),R(a,2,b,3),R(b,1,c,2),L([[a,3],[b,2],[c,4]])];}
function construction(n){assert(n>=3);let ops=n%2?base:baseEven;for(let k=n%2?3:4;k<n;k+=2){const w=growW(k-1);ops=[...invert(w),...ops,...w];}return ops;}
function act(v,n,ops){for(const op of ops)v=apply(v,n,op);return v;}
function ideal(v,n){const mask=(1<<n)-1,x=v&mask,z=v>>>n,a=parity(x),b=parity(z),xx=x^(((n%2?a:0)^b)?mask:0),zz=z^(a?mask:0);return xx|(zz<<n);}
const checks=[];for(let n=3;n<=15;n++){
 const ops=construction(n),cnot=ops.filter(o=>o.type==='R').length;assert.equal(cnot,4*n-(n%2?7:8));
 for(let j=0;j<2*n;j++)assert.equal(act(1<<j,n,ops),ideal(1<<j,n),`Incorrect generator n=${n},j=${j}`);
 for(const op of ops)if(op.type==='R')assert.equal(Math.abs(op.factors[0][0]-op.factors[1][0]),1);
 let score=null;if(n<=9){score=0;const labels=[0];for(let j=0;j<n;j++){const old=labels.splice(0);for(const v of old)for(const axis of[1,2,3])labels.push(v|((axis&1)<<j)|((axis>>>1)<<(n+j)));}
 for(const v of labels){const o=act(v,n,ops);let b=(o&((1<<n)-1))|(o>>>n),w=0;while(b){w+=b&1;b>>>=1;}score+=3**(n-w);}
 assert.equal(score,n%2?(3*5**n+3**n-6)/4:(3*5**n-3**n+2)/4);}
 checks.push({n,cnot,previousSeparateRotationBound:4*n-6,allGeneratorsVerified:2*n,fullSupportScore:score,expectedScore:n%2?(3*5**n+3**n-6)/4:(3*5**n-3**n+2)/4});
}
const word4=['IYYI','YZII','IIXY','IYYI','ZXII','IIZZ','IYYI'];
const ops4=word4.map(s=>({type:'R',sign:1,factors:[...s].map((a,j)=>[j,'IXZY'.indexOf(a)]).filter(x=>x[1])}));
const rows4=[];function pauliName(v,n){let s='';for(let j=0;j<n;j++)s+='IXZY'[((v>>>j)&1)+2*((v>>>(n+j))&1)];return s;}
for(let v=0;v<256;v++)if(((v&15)|(v>>>4))===15){const o=act(v,4,ops4);let b=(o&15)|(o>>>4),w=0;while(b){w+=b&1;b>>>=1;}rows4.push({input:pauliName(v,4),outputIgnoringPhase:pauliName(o,4),weight:w,contribution:3**(4-w)});}
const score4=rows4.reduce((s,r)=>s+r.contribution,0);assert.equal(rows4.length,81);assert.equal(score4,449);
for(const op of ops4)assert.equal(op.factors[1][0]-op.factors[0][0],1);
const report={scope:'Ancilla-free CNOT plus one-qubit Clifford, nearest-neighbor chain, n>=3',theorem:'There is a circuit with <=4n-7 CNOTs for odd n>=3, or <=4n-8 CNOTs for even n>=4, whose symplectic action equals U*_n=R(X^n)R(Z^n). Therefore it attains the known optimal Clifford full-support shadow score.',
 proof:{base:'Odd: five rotations with input frame [1,4,1] and output frame [4,3,1]. Even: eight rotations with input frame [0,3,1,0] and output frame [3,2,4,3]. Neither base uses wire permutations.',extension:'W maps X at the old endpoint to XXX and Z to ZZZ, modulo signs. The chronological circuit W^{-1}; U_n; W gives U_(n+2) modulo a Pauli. Four adjacent rotations each way add eight CNOTs.',count:'Odd: 5 + 8((n-3)/2) = 4n-7. Even: 8 + 8((n-4)/2) = 4n-8.',phase:'Identical symplectic action implies a Pauli difference between Clifford circuits; such a difference is a product of one-qubit Paulis and does not change score or CNOT count.'},
 localFrameCodes:permutations.map((images,code)=>({code,imagesOfXZY:images,timeOrderedSingleQubitGates:[[],['H','S','H'],['H'],['H','S'],['S','H'],['S']][code]})),
 extensionPauliTable:[['initial','XII','ZII'],['R(XXI)','XII','YXI'],['R(IZX)','XII','YYX'],['R(ZYI)','YYI','XIX'],['R(IXZ)','YZZ','XXY'],['local codes (3,2,4)','XXX','ZZZ']],
 base,baseEven,growWForEndpoint2:growW(2),checks,limitations:['Separate exact BFS proves n=3 and n=4 minimum counts; see clifford_bfs_independent.json and clifford4_bfs_chain.json.','For n>=5 this is a constructive upper bound.','The n=4 eight-CNOT exact-action recursion base is distinct from the seven-CNOT score-optimal witness, even under arbitrary input/output local Cliffords and wire permutations.','No general CNOT optimum or arbitrary-unitary conjecture is claimed.'],n4SevenCnotWitness:{word:word4,operations:ops4,score:score4,rows:rows4,minimality:'Seven is minimal by the separate complete lower-layer BFS in clifford4_bfs_chain.json.',inequivalence:'Not local-Clifford/permutation equivalent to U*_4: rank-one block positions force a net reversal, but the middle-cut cross ranks are 3 versus 4. See clifford4_classes_independent_audit.json.',correction:'Earlier prose incorrectly inferred wire-reversal equivalence from the rank-one block pattern alone. The inference is withdrawn; the score and gate-count certificates were unaffected.'}};
fs.writeFileSync(path.join(__dirname,'clifford_chain_family_certificate.json'),JSON.stringify(report,null,2));console.log(JSON.stringify(checks,null,2));
