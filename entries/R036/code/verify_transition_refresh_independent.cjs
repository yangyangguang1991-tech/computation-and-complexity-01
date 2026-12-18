'use strict';
// Exact integer polynomial-convolution audit of published million-pair quantiles.
const U=1n<<144n;
function choose(n,r){if(r<0||r>n)return 0n;let a=1n;for(let i=1;i<=Math.min(r,n-r);i++)a=a*BigInt(n+1-i)/BigInt(i);return a}
function truncated(k,ys){let f=[1n];for(const [w,number] of ys){
    let g=Array(w+1).fill(0n);g[0]=8n;g[w]=1n;
    function mult(a,b){const z=Array(Math.min(k,a.length+b.length-1)).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length&&i+j<k;j++)z[i+j]+=a[i]*b[j];return z}
    let n=number;while(n){if(n&1)f=mult(f,g);n>>=1;if(n)g=mult(g,g)}
  }
  return f.reduce((x,y)=>x+y,0n)
}
function power(good,n){const den=9n**BigInt(n);let a=good*U/den,b=(good*U+den-1n)/den,x=U,y=U,e=1e6;
  while(e){if(e&1){x=x*a/U;y=(y*b+U-1n)/U}e>>=1;if(e){a=a*a/U;b=(b*b+U-1n)/U}}
  return [x,y>U?U:y]
}
function cdf(t,k,rnd){
  if(!rnd){const z=power(9n**BigInt(t)-truncated(k,[[1,t]]),t);return [...z,U]}
  let lo=0n,hi=0n,wt=0n;for(let n=Math.ceil(t/3);n<=t;n++)for(const last of [1,2,3]){
    const r=(t-last-(n-1))/2;if(!Number.isInteger(r)||r<0||r>=n)continue;
    const bad=truncated(k,[[1,n-1-r],[3,r],[last,1]]);
    const [a,b]=power(9n**BigInt(n)-bad,n);const w=choose(n-1,r)*BigInt(last===1?2:1)*(1n<<BigInt(t-n));
    lo+=w*a;hi+=w*b;wt+=w;
  }
  if(wt!==(1n<<BigInt(t)))throw Error('mass');return [lo,hi,wt*U]
}
const result={};
for(const [k,ind,mix] of [[1,[108,121,143],[210,241,289]],[14,[328,346,378],[497,535,598]]]){
  for(const rand of [false,true]){
    const key=k+'_'+(rand?'mixed':'unit');result[key]=[];
    for(const [j,[a,b]] of [[1n,20n],[1n,2n],[19n,20n]].entries()){
      const n=(rand?mix:ind)[j],left=cdf(n-1,k,rand),right=cdf(n,k,rand);
      if(left[1]*b>=a*left[2]||right[0]*b<a*right[2])throw Error(key+' '+n);
      result[key].push(n)
    }
  }
}
console.log(JSON.stringify(result,null,2));
