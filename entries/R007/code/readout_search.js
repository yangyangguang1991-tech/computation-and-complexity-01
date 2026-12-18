'use strict';
// Jacobi diagonalization of real symmetric matrices.
function eigSym(matrix) {
  const size=matrix.length, a=matrix.map(row=>Array.from(row));
  for(let iter=0;iter<100*size*size;iter++){
    let p=0,q=0,big=0;
    for(let i=0;i<size;i++)for(let j=0;j<i;j++){
      const w=Math.abs(a[i][j]);
      if(w>big){p=i;q=j;big=w;}
    }
    if(big<2e-16) return a.map((r,i)=>r[i]).sort((x,y)=>y-x);
    const b=a[p][q], shift=(a[q][q]-a[p][p])/(2*b);
    const tan=(shift<0?-1:1)/(Math.abs(shift)+Math.hypot(1,shift));
    const co=1/Math.hypot(1,tan), si=tan*co;
    a[p][p]-=b*tan;
    a[q][q]+=b*tan;
    a[p][q]=a[q][p]=0;
    for(let j=0;j<size;j++)if(j!==p&&j!==q){
      const u=a[j][p],v=a[j][q];
      a[p][j]=a[j][p]=co*u-si*v;
      a[q][j]=a[j][q]=si*u+co*v;
    }
  }
  throw Error('Symmetric eigensolver failed to converge');
}
function normalize(vector) {
  const r=Math.sqrt(vector.reduce((s,[a,b])=>s+a*a+b*b,0));
  if(!(r>0&&Number.isFinite(r)))throw Error('Invalid norm');
  return vector.map(([a,b])=>[a/r,b/r]);
}
function norm(matrix){
  // Realification of a Hermitian matrix doubles each eigenvalue.
  const block=matrix.map(row=>row.map(z=>z[0]).concat(row.map(z=>-z[1])))
     .concat(matrix.map(row=>row.map(z=>z[1]).concat(row.map(z=>z[0]))));
  return eigSym(block).reduce((s,x)=>s+Math.abs(x),0)*0.5;
}
module.exports={normalize,norm,eigSym};
