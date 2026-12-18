'use strict';
/*
 * Exact checks for the upper end of the six-message proof.
 * Run "node verify_binary_six.cjs". No input files or dependencies.
 * Coordinates are nonconstant 6-bit columns, complemented so the first bit
 * is zero. All extrema are over integers. Division for nonnegative integer
 * quotients is floored, and all operands remain small safe integers.
 */
const assert = require('node:assert/strict');
const C2 = n => n*(n-1)/2;
const phi = (t,k=0) => C2(Math.max(t-k,0));
const w = x => x.toString(2).replace(/0/g,'').length;
const base = [7,11,13,14,19,21,22,25,26,28];
const A = [7,11,13,19,21,25,30], B = [7,11,13,19,21,25,14];
const extra = [[],[7],[7,11],[7,11,21],[7,11,21,25],[7,11,19,21,25],
               [7,11,13,19,21,25],A,base.slice(0,8),base.slice(0,9)];
const masks = Array.from({length:63},(_,i)=>i+1).filter(a=>2<=w(a)&&w(a)<=5);
const sign = Array.from({length:64},(_,a)=>w(a)%2?-1:1);
const same = (a,c) => (a&c)===0 || (a&c)===a;
function profile(C) {
    const p = [[],[],[],[],[],[]];
    for (const a of masks) p[w(a)].push(C.filter(c=>same(a,c)).length);
    return p;
}
function score(p,k) {
    return p.reduce((s,row,j)=>s+(j%2?-1:1)*row.reduce((v,a)=>v+phi(a,k),0),0);
}
// r, l=k-4*tau, H, branch. "*" means no restriction. The nonweak
// target also satisfies its high bound against all (including weak) tables.
const cases = [[2,0,2,'*'],[3,0,6,'*'],[4,0,12,'*'],[5,0,20,'*'],
               [5,1,4,'*'],[6,0,30,'*'],[6,1,8,'*'],[7,1,14,'A'],
               [7,1,15,'B'],[7,2,2,'B'],[8,2,5,'*']];
function targets() {
    const p=profile(base);
    for (let i=2;i<=5;i++) assert(p[i].every(v=>v===[0,0,4,1,0,0][i]));
    for (let r=0;r<10;r++) {
        for (const branch of r===7?['A','B']:['*']) {
            const z=profile(branch==='B'?B:extra[r]);
            const min=Math.min(...z[2]), max=Math.max(...z[2]);
            assert(Math.max(...z[3])-Math.min(...z[3])<=1);
            assert(Math.max(...z[4])<=1 && Math.max(...z[5])===0);
            const found=[];
            for(let l=min;l<=max-2;l++)
                found.push([r,l,z[2].reduce((a,b)=>a+phi(b,l),0),branch]);
            assert.deepEqual(cases.filter(v=>v[0]===r&&v[3]===branch),found);
        }
    }
}
// J(n,s,h) is the least sum of p(y)=C((y+1)_+,2) over n integers
// of parity h and total s. Discrete convexity gives the equalized minimum.
function J(n,s,h) {
    if(n===0) return s===0?0:Infinity;
    if ((s-h*n)%2!==0) return Infinity;
    const y=2*Math.floor((s-h*n)/(2*n))+h;
    const t=(s-n*y)/2;
    assert(Number.isInteger(t)&&0<=t&&t<n);
    return (n-t)*phi(y+1)+t*phi(y+3);
}
function parity(r,l,H,branch) {
    const T0=6*r-15*(l+1), o=(r-l-1)&1;
    const unresolved=[];
    let checked=0;
    // p(y)>=y. If P2<H then e<=H-1-T0. Both C and T-C
    // are <=H-1, whence |C|<=H-1+|T|. No bound on n is used.
    for(let e=0;e<=H-1-T0;e++) {
        if(branch==='B' && e!==0) continue;
        const T=T0+e, lim=H-1+Math.abs(T);
        for(let m=(r+e)&1;m<=3;m+=2) {
            const d=m*(6-m);
            let first=Infinity;
            for(let C=-lim;C<=lim;C++) {
                first=Math.min(first,J(d,C,1-o)+J(15-d,T-C,o));
                checked++;
            }
            if(first>=H) continue;
            // Remaining positive e cases have m=1 and e<=2. There are
            // exactly e splits 2+4 and no 1+5. Each 2+4 shifts the
            // small group's single row sum by +1 or -1.
            assert(e===0 || (m===1&&e<=2));
            const second=[];
            for(let S=-e;S<=e;S+=2) {
                const U=m*(2*r-5*(l+1))+S;
                let best=Infinity;
                for(let C=-lim;C<=lim;C++) {
                    if((U-C)%2!==0) continue;
                    const X=(U-C)/2, Y=T-X-C;
                    best=Math.min(best,J(d,C,1-o)+J(C2(m),X,o)+J(C2(6-m),Y,o));
                }
                assert(best>=H);
                second.push([S,Number.isFinite(best)?best:null]);
            }
            unresolved.push({e,m,first,second});
        }
    }
    return {checked,unresolved};
}
// Least sum phi(b_i) over d integers of given sum, unconstrained parity.
function F(s,d=3) {
    const a=Math.floor(s/d), b=s-a*d;
    return (d-b)*phi(a)+b*phi(a+1);
}
// If a competitor scored <H, then P2<=D. Any active triple of
// excess m=u-k>=2 accounts for at least F(N+2m) in its three edges.
// Each edge occurs in four triples. Ratios are compared by products.
function improve(D,N,H,cap=Infinity) {
    const trace=[D];
    while(D>=F(N+4)) {
        let num=0, den=1;
        for(let m=2; m<=cap && F(N+2*m)<=D; m++) {
            const f=F(N+2*m);
            if(C2(m)*den>num*f) { num=C2(m); den=f; }
        }
        const next=H-1+Math.floor(4*D*num/den);
        if(next>=D) break;
        D=next; trace.push(D);
    }
    return trace;
}
function exceptional16() {
    const D=112,N=12,H=30;
    assert(F(N+16)>D && F(N+14)===100);
    const small=improve(D,N,H,5);
    assert(small.at(-1)<F(N+4));
    // If a triple has m>=6, no other one can have m>=5.
    assert(F(24)+F(22)>D);
    let joint=Infinity;
    for(let x=6;x<=12;x++) {
        // Shared edge z-k=x is between max(m1,m2) and n-k.
        joint=Math.min(joint,phi(x)+F(24-x,2)+F(22-x,2));
    }
    assert(joint>D);
    const large=[D];
    assert(F(24)===84 && F(20)===57);
    for(let m=2;m<=4;m++) assert(C2(m)*57<=6*F(12+2*m));
    while(large.at(-1)>=84) {
        const d=29+21+Math.floor(6*(4*large.at(-1)-84)/57);
        assert(d<large.at(-1));
        large.push(d);
    }
    return {joint,small,large};
}
function strong(r,l,H) {
    const D=Math.floor((15*H-1)/4);
    // n<=7 is exhausted separately. For larger n use the smallest
    // possible N=n-k=r-l+6*tau. F is increasing, so a proof for this N
    // also excludes every larger N in the same residue class.
    let N=r-l+6*(r>=8?0:1),special=null;
    if(r===6&&l===0) {special=exceptional16();N+=6;}
    const trace=improve(D,N,H);
    assert(trace.at(-1)<F(N+4));
    return {N,Fmin:F(N+4),trace,special};
}
// Direct enumeration of all multisets, allowing repeated messages as
// a relaxation. A permutation of the columns never changes the score.
function small(n) {
    const inc=Array.from({length:32},(_,c)=>masks.filter(a=>same(a,c)));
    const nw=Array.from({length:32},(_,c)=>+(w(c)!==3));
    const hit=new Int8Array(64);
    const table=Array.from({length:8},(_,t)=>[phi(t),phi(t,1),phi(t,2)]);
    const best=[[999,999,999],[999,999,999]],counts=[0,0];
    function visit(left,start,flag) {
        if(left===0) {
            counts[flag]++;
            let a=0,b=0,c=0;
            for(let i=0;i<masks.length;i++) {
                const k=masks[i], s=sign[k], v=table[hit[k]];
                a+=s*v[0]; b+=s*v[1]; c+=s*v[2];
            }
            const v=best[flag];
            if(a<v[0])v[0]=a;if(b<v[1])v[1]=b;if(c<v[2])v[2]=c;
            return;
        }
        for(let c=start;c<32;c++) {
            const vec=inc[c];
            for(let i=0;i<vec.length;i++)hit[vec[i]]++;
            visit(left-1,c,nw[c]|flag);
            for(let i=0;i<vec.length;i++)hit[vec[i]]--;
        }
    }
    visit(n,1,0);
    const target=profile(extra[n]);
    const weak=n===7?profile(B):target;
    assert.deepEqual(best[0],[0,1,2].map(k=>score(weak,k)));
    assert.deepEqual(best[1],[0,1,2].map(k=>score(target,k)));
    assert(Math.max(...target[2],...weak[2])<=4);
    let total=1;
    for(let i=1;i<=n;i++)total=total*(30+i)/i;
    assert.equal(counts[0]+counts[1],total);
    return {n,total,counts,best};
}
targets();
const high=cases.map(([r,l,H,b])=>({r,l,H,b,parity:parity(r,l,H,b),strong:strong(r,l,H)}));
const finite=[3,4,5,6,7].map(small);
console.log(JSON.stringify({high,finite},null,2));

