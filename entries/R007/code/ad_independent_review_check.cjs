// Independent audit: general complex rank-two projectors, without the
// canonical rank-two parametrization used in the main verification script.
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict'),crypto=require('node:crypto');
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[0],a[1]-b[1]],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],conj=a=>[a[0],-a[1]],scale=(a,c)=>[a[0]*c,a[1]*c];
const zeros=()=>Array.from({length:4},()=>Array.from({length:4},()=>[0,0]));
let seed=0x946bc31f;function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed+.5)/4294967296;}
function gaussian(){return Math.sqrt(-2*Math.log(rand()))*Math.cos(2*Math.PI*rand());}
function orthogonalColumns(count){const cols=[];for(let k=0;k<count;k++){let v=Array.from({length:4},()=>[gaussian(),gaussian()]);for(const w of cols){let dot=[0,0];for(let j=0;j<4;j++)dot=add(dot,mul(conj(w[j]),v[j]));v=v.map((z,j)=>sub(z,mul(w[j],dot)));}const norm=Math.sqrt(v.reduce((s,z)=>s+z[0]**2+z[1]**2,0));cols.push(v.map(z=>scale(z,1/norm)));}return cols;}
function outer(v){return v.map(a=>v.map(b=>mul(a,conj(b))));}
function sumMatrices(a,b){return a.map((row,i)=>row.map((z,j)=>add(z,b[i][j])));}
function removePartialTraceA(M){const result=M.map(row=>row.map(z=>z.slice()));for(let b=0;b<2;b++)for(let c=0;c<2;c++){const tr=scale(add(M[b][c],M[2+b][2+c]),.5);result[b][c]=sub(result[b][c],tr);result[2+b][2+c]=sub(result[2+b][2+c],tr);}return result;}
function amplitudeB(M,q,adjoint){const O=zeros(),g=1-q,r=Math.sqrt(q);for(let a=0;a<2;a++)for(let c=0;c<2;c++){
 const i=2*a,j=2*c;if(adjoint){O[i][j]=M[i][j].slice();O[i+1][j+1]=add(scale(M[i][j],g),scale(M[i+1][j+1],q));}else{O[i][j]=add(M[i][j],scale(M[i+1][j+1],g));O[i+1][j+1]=scale(M[i+1][j+1],q);}
 O[i][j+1]=scale(M[i][j+1],r);O[i+1][j]=scale(M[i+1][j],r);
 }return O;}
function eig(M){const A=Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>i<4?(j<4?M[i][j][0]:-M[i][j-4][1]):(j<4?M[i-4][j][1]:M[i-4][j-4][0])));
 for(let iter=0;iter<400;iter++){let p=0,q=1,best=Math.abs(A[p][q]);for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)if(Math.abs(A[i][j])>best){best=Math.abs(A[i][j]);p=i;q=j;}if(best<1e-13)break;
 const tau=(A[q][q]-A[p][p])/(2*A[p][q]),t=(tau>=0?1:-1)/(Math.abs(tau)+Math.sqrt(1+tau*tau)),c=1/Math.sqrt(1+t*t),s=t*c,ap=A[p][p],aq=A[q][q],off=A[p][q];
 for(let k=0;k<8;k++)if(k!==p&&k!==q){const x=A[k][p],y=A[k][q];A[k][p]=A[p][k]=c*x-s*y;A[k][q]=A[q][k]=s*x+c*y;}
 A[p][p]=ap-t*off;A[q][q]=aq+t*off;A[p][q]=A[q][p]=0;
 }return A.map((row,j)=>row[j]);}
function G(q){return q<=.4?1:q/2+q*Math.sqrt((q+2)/(4*q-1));}
const traceNorm=M=>eig(M).reduce((s,x)=>s+Math.abs(x),0)/2;
let maxRank2Excess=-Infinity,maxStateExcess=-Infinity,maxAttainmentError=0;
const rank2Cases=5000,stateCases=3000;
for(let k=0;k<rank2Cases;k++){
 const q=k<10?[0,1,.4,.5,.25,.999999,.000001,.399999,.400001,.75][k]:rand();
 const columns=orthogonalColumns(2),P=sumMatrices(outer(columns[0]),outer(columns[1])),U=P.map((row,i)=>row.map((z,j)=>sub(scale(z,2),[i===j?1:0,0])));
 const J=removePartialTraceA(amplitudeB(U,q,true)),norm=Math.max(...eig(J).map(Math.abs));
 maxRank2Excess=Math.max(maxRank2Excess,norm-Math.max(1,Math.sqrt(2*q)));
}
for(let k=0;k<stateCases;k++){
 const q=k<5?[0,.4,.5,1,.25][k]:rand(),rho=outer(orthogonalColumns(1)[0]),H=removePartialTraceA(amplitudeB(rho,q,false));maxStateExcess=Math.max(maxStateExcess,traceNorm(H)-G(q));
}
for(let k=0;k<=500;k++){
 const q=k/500,x=q<=.4?1:2*(1-q)/Math.sqrt((4*q-1)*(q+2)),psi=[[Math.sqrt((1+x)/2),0],[0,0],[0,0],[Math.sqrt((1-x)/2),0]],H=removePartialTraceA(amplitudeB(outer(psi),q,false));
 maxAttainmentError=Math.max(maxAttainmentError,Math.abs(traceNorm(H)-G(q)));
}
assert(maxRank2Excess<1e-10);assert(maxStateExcess<1e-10);assert(maxAttainmentError<1e-10);
const result={status:'PASS',scope:'Independent numerical spot-check of arbitrary complex rank-two projectors; analytic proof is reviewed separately and is not inferred from these samples.',rank2Cases,stateCases,attainmentCases:501,maxRank2Excess,maxStateExcess,maxAttainmentError,implementation:'Independent complex matrix Kraus/adjoint action and realified symmetric Jacobi eigenvalue calculation; no import of main verification code or rank-two canonical parametrization.'};
fs.writeFileSync(path.join(__dirname,'amplitude_damping_independent_check.json'),JSON.stringify(result,null,2));console.log(JSON.stringify(result,null,2));
