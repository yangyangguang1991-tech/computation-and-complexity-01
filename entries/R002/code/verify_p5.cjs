// Run: node verify_p5.cjs. Exact rational checks, not a proof of nonexistence.
const fs=require('fs'),path=require('path');
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a}
class Q{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.a=a/g;this.b=b/g}add(q){return new Q(this.a*q.b+q.a*this.b,this.b*q.b)}sub(q){return this.add(new Q(-q.a,q.b))}mul(q){return new Q(this.a*q.a,this.b*q.b)}div(q){return new Q(this.a*q.b,this.b*q.a)}eq(q){return this.a===q.a&&this.b===q.b}str(){return this.b===1n?''+this.a:`${this.a}/${this.b}`}}
const one=new Q(1),zero=new Q(0),half=new Q(1,2),quarter=new Q(1,4);
function permutations(xs){if(!xs.length)return [[]];return xs.flatMap((v,i)=>permutations(xs.filter((_,j)=>j!==i)).map(p=>[v,...p]))}
function permLaw(n,w){const adj=Array.from({length:n},(_,i)=>(i?1<<(i-1):0)|(i<n-1?1<<(i+1):0)),out=new Map();for(const pi of permutations([...w.keys()])){let total=w.reduce((s,q)=>s.add(q),zero),p=one,s=0;for(const v of pi){p=p.mul(w[v].div(total));total=total.sub(w[v]);if(!(s&adj[v]))s|=1<<v}out.set(s,(out.get(s)||zero).add(p))}return out}
const report={status:'PASS',method:'Exact BigInt rational Plackett-Luce permutation enumeration, independent from first-accepted-vertex formulas.',p5FormulaVectors:0,p4TargetDistributions:0,boundary:[]};
for(let ai=1;ai<=4;ai++)for(let bi=1;bi<=4;bi++)for(let ci=1;ci<=4;ci++)for(let di=1;di<=4;di++)for(let ei=1;ei<=4;ei++){
 const [a,b,c,d,e]=[ai,bi,ci,di,ei].map(v=>new Q(v)),S=a.add(b).add(c).add(d).add(e),L=a.add(b),R=d.add(e),ls=permLaw(5,[a,b,c,d,e]);
 const B=a.mul(d).div(S).mul(one.div(c.add(R)).add(one.div(L))),C=b.mul(d).div(S).mul(one.div(R).add(one.div(L))),D=b.mul(e).div(S).mul(one.div(R).add(one.div(L.add(c))));
 if(!ls.get(9).eq(B)||!ls.get(10).eq(C)||!ls.get(18).eq(D)||!ls.get(21).eq(one.sub(B).sub(C).sub(D)))throw Error('P5 formula');
 if(B.eq(C)&&ai<=bi)throw Error('left strict inequality');if(D.eq(C)&&ei<=di)throw Error('right strict inequality');
 const bound=b.div(L).mul(d.div(R));if(C.sub(bound).a>0n)throw Error('necessary event bound');
 report.p5FormulaVectors++;
}
for(let pi=1;pi<=6;pi++)for(let qi=1;qi<=6;qi++)for(let ri=1;ri<=6;ri++){
 const p=new Q(pi,pi+qi+ri),q=new Q(qi,pi+qi+ri),r=new Q(ri,pi+qi+ri),alpha=q.div(q.add(r)).add(p.add(q)).mul(half),beta=q.div(alpha),t=one.sub(beta).sub(p).div(one.sub(beta).mul(one.sub(alpha)));
 const rates=[alpha.mul(t),one.sub(alpha).mul(t),one.sub(beta).mul(one.sub(t)),beta.mul(one.sub(t))];if(rates.some(q=>q.a<=0n))throw Error('positive rate');
 const ls=permLaw(4,rates);if(!ls.get(5).eq(p)||!ls.get(9).eq(q)||!ls.get(10).eq(r))throw Error('P4 inverse');report.p4TargetDistributions++;
}
const integerP4=permLaw(4,[14,10,9,12].map(v=>new Q(v)));if([...integerP4.values()].some(q=>!q.eq(new Q(1,3))))throw Error('P4 integer rates');
report.p4UniformRates=[14,10,9,12];
for(const k of [1,10,100,1000,10000]){const e=new Q(1,k),ls=permLaw(5,[one,one,e,one,one]);let tv=zero;for(const p of ls.values()){const d=p.sub(quarter);tv=tv.add(new Q(d.a<0n?-d.a:d.a,d.b))}tv=tv.mul(half);const formula=e.mul(e.mul(new Q(3)).add(new Q(10))).div(new Q(4).mul(e.add(new Q(2))).mul(e.add(new Q(4))));if(!tv.eq(formula))throw Error('TV');report.boundary.push({epsilon:e.str(),totalVariation:tv.str(),probabilities:[...ls].map(([mask,p])=>({mask,p:p.str()}))})}
fs.writeFileSync(path.join(__dirname,'p5_checks.json'),JSON.stringify(report,null,2));console.log(JSON.stringify(report,null,2));
