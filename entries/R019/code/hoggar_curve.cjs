'use strict';
const assert = require('node:assert/strict');
function gcd(x,y) { while (y) [x,y]=[y,x%y]; return x; }
function rational(text) {
  if (!/^(?:\d+\/\d+|\d+(?:\.\d+)?)$/.test(text)) throw Error('Enter a positive fraction or decimal.');
  let p,q;
  if (text.includes('/')) [p,q]=text.split('/').map(BigInt);
  else {
    const [whole,part='']=text.split('.');
    p=BigInt(whole+part); q=10n**BigInt(part.length);
  }
  if (p<=0n || q<=0n || p>q) throw Error('The threshold must lie in (0,1].');
  return [p,q];
}
// p/q = epsilon squared. Every comparison, including at breakpoints, is exact.
function curve(p,q) {
  let best={high:0,low:0,num:1n,den:1n};
  for (let low=0;low<=4;low++) {
    let required=p*9n**BigInt(low), available=q;
    if (required>available) continue;
    let high=0;
    while (9n*required <= 2n*available) {
      required*=9n; available*=2n; high++;
    }
    const num=36n**BigInt(high)*9n**BigInt(low),den=7n**BigInt(high);
    if (num*best.den>best.num*den) best={high,low,num,den};
  }
  return best;
}
function selfTest() {
  assert.ok(2n**7n>3n**4n && 36n**7n>7n**7n*9n**5n);
  for(let h=0;h<=14;h++) for(let l=0;l<=10;l++) {
    const numerator=2n**BigInt(h),denominator=9n**BigInt(h+l);
    for(const offset of [-1n,0n,1n]) {
      const p=2n*numerator+offset,q=2n*denominator;
      if (p>q) continue;
      const best=curve(p,q);
      assert.ok(2n**BigInt(best.high)*q>=9n**BigInt(best.high+best.low)*p);
      for(let j=0; 9n**BigInt(j)*p<=q;j++) {
        for(let i=0; 9n**BigInt(i+j)*p<=2n**BigInt(i)*q;i++) {
          assert.ok(best.num*7n**BigInt(i)>=best.den*36n**BigInt(i)*9n**BigInt(j));
        }
      }
    }
  }
  console.log('PASS: exact breakpoints and neighboring rational thresholds against unrestricted enumeration.');
}
if (require.main === module) {
  const args=process.argv.slice(2);
  if (args.length===1 && args[0]==='--test') selfTest();
  else {
    const squared=args[0]==='--squared';
    if ((squared && args.length!==2)||(!squared && args.length!==1)) throw Error('Usage: node hoggar_curve.cjs [--squared] 2/9 or node hoggar_curve.cjs --test');
    let [p,q]=rational(args[squared?1:0]);
    if (!squared) { p*=p; q*=q; }
    const best=curve(p,q),d=gcd(best.num,best.den);
    console.log(JSON.stringify({high:best.high,low:best.low,fractionalChromaticNumber:String(best.num/d)+'/'+String(best.den/d)},null,2));
  }
}
