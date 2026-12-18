'use strict';
const fs=require('node:fs'),path=require('node:path'),s=require('./beta_or_search.cjs');
function key(mask){const values=[];for(let shift=0;shift<5;shift++)for(const sign of[1,-1]){let t=0;for(let i=0;i<5;i++)if((mask>>i)&1)t|=1<<((shift+sign*i+10)%5);values.push(t);}return Math.min(...values);}
function alpha(g){let best=0;for(let m=0;m<1<<g.length;m++){let n=0,ok=true;for(let i=0;i<g.length;i++)if((m>>i)&1){n++;for(let j=0;j<i;j++)if(((m>>j)&1)&&g[i][j])ok=false;}if(ok&&n>best)best=n;}return best;}
const results=[];for(let mask=0;mask<32;mask++)if(key(mask)===mask&&mask!==0&&mask!==31){let g=s.cycle(5).map((r,i)=>[...r,(mask>>i)&1]);g.push(Array.from({length:6},(_,i)=>i<5?(mask>>i)&1:0));const expected=2*alpha(g),r=s.run('C5_OR_C5plus_'+mask,s.orProduct(s.cycle(5),g),8,500);results.push({mask,expected,best:r.best.value,n:r.representation.n,excess:r.best.value-expected});console.log(JSON.stringify({event:'comparison',...results.at(-1)}));}
fs.writeFileSync(path.join(__dirname,'beta_or_extensions.json'),JSON.stringify({status:'EXPLORATORY',results},null,2));
