'use strict';
// Exact graph coloring and independent coverage checks, using only Node built-ins.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');

function covers(a, b) {
  let pairs = 0;
  for (let i = 0; i < a.length; i++) pairs |= 1 << (3*Number(a[i])+Number(b[i]));
  return pairs === 511;
}

function adjacency(words) {
  return words.map((a, i) => words.flatMap((b, j) => i !== j && covers(a,b) ? [j] : []));
}

function colorGraph(adj, count, maximumVisits=Infinity) {
  const colors = Array(adj.length).fill(-1);
  let visits = 0;
  // Fix a greedy clique to distinct first colors. Color permutations justify the fixing.
  const clique = [];
  const degreeOrder = adj.map((_,i)=>i).sort((a,b)=>adj[b].length-adj[a].length);
  for (const i of degreeOrder) if (clique.every(j=>adj[i].includes(j))) clique.push(i);
  if (clique.length > count) return {colors:null, visits, fixedClique:clique.length};
  clique.forEach((v,c)=>{colors[v]=c;});
  function extend(left) {
    visits++;
    if (visits>maximumVisits) throw new RangeError('Exploratory search node budget');
    if (left===0) return true;
    let selected=-1, smallest=count+1, degree=-1, choices=0;
    for (const i of degreeOrder) {
      if (colors[i]!==-1) continue;
      let available=(1<<count)-1, remaining=0;
      for (const j of adj[i]) {
        if (colors[j]===-1) remaining++;
        else available &= ~(1<<colors[j]);
      }
      if (!available) return false;
      let total=0;
      for (let k=available;k;k&=k-1) total++;
      if (total<smallest || (total===smallest && remaining>degree)) {
        selected=i; smallest=total; degree=remaining; choices=available;
      }
    }
    for (let c=0;c<count;c++) if (choices & (1<<c)) {
      colors[selected]=c;
      if (extend(left-1)) return true;
    }
    colors[selected]=-1;
    return false;
  }
  return {colors:extend(adj.length-clique.length)?colors:null, visits, fixedClique:clique.length};
}

function partitions(length, callback) {
  // Restricted-growth words enumerate arbitrary partitions into three unlabeled blocks once.
  const values = Array(length).fill(0);
  function visit(i, used) {
    if (i===length) {if (used===3) callback(values.join(''));return;}
    for (let symbol=0;symbol<Math.min(used+1,3);symbol++) {
      values[i]=symbol;
      visit(i+1,Math.max(used,symbol+1));
    }
  }
  visit(0,0);
}

function fiveColumns(extra) {
  // Fix two columns with all nine ordered pairs in the first nine rows.
  const base = Array.from({length:9},(_,i)=>i).concat(extra);
  const left=base.map(x=>Math.floor(x/3)).join(''), right=base.map(x=>x%3).join('');
  const options=[];
  partitions(base.length,w=>{if (covers(left,w)&&covers(right,w)) options.push(w);});
  const adj=adjacency(options);
  for (let i=0;i<options.length;i++) for (const j of adj[i]) if (j>i) {
    const k=adj[i].find(x=>x>j && adj[j].includes(x));
    if (k !== undefined) return {columns:[left,right,options[i],options[j],options[k]],candidates:options.length};
  }
  return {columns:null,candidates:options.length,compatiblePairs:adj.reduce((s,x)=>s+x.length,0)/2};
}

function verify(file) {
  const data=JSON.parse(fs.readFileSync(file,'utf8')), words=data.vertices;
  assert.ok(words.length>4 && words.every(w=>/^[012]{9}$/.test(w)));
  const adj=adjacency(words), edges=adj.reduce((s,x)=>s+x.length,0)/2;
  assert.equal(data.fiveColoring.length,words.length);
  assert.ok(data.fiveColoring.every(x=>Number.isInteger(x)&&x>=0&&x<5));
  adj.forEach((row,i)=>row.forEach(j=>assert.notEqual(data.fiveColoring[i],data.fiveColoring[j])));
  const seen = new Set([0]);
  for (const i of seen) for (const j of adj[i]) seen.add(j);
  assert.equal(seen.size,words.length);
  const refutation=colorGraph(adj,4);
  assert.equal(refutation.colors,null);
  const canDelete=words.map((_,i)=>colorGraph(adjacency(words.filter((_,j)=>i!==j)),4).colors!==null);
  const ten=fiveColumns([0]); // Row and symbol permutations normalize the duplicated pair to (0,0).
  assert.equal(ten.columns,null);
  let eleven;
  for (let second=0;second<9;second++) {
    eleven=fiveColumns([0,second]);
    if (eleven.columns) break;
  }
  assert.ok(eleven.columns && adjacency(eleven.columns).every(row=>row.length===4));
  const full=[];
  partitions(9,w=>{if ([0,1,2].every(a=>w.split(String(a)).length===4)) full.push(w);});
  assert.equal(full.length,280);
  assert.ok(adjacency(full).every(row=>row.length===36));
  // A color class contained in a fixed pair-star could be enlarged to that star.
  const remainder=full.filter(w=>w[0]!==w[1]);
  const noStar=colorGraph(adjacency(remainder),4);
  assert.equal(remainder.length,210);assert.equal(noStar.colors,null);
  // Stabilize the unordered pair of rows {0,1}. On its complement the group
  // is transitive, so after fixing the first removed column only 209 partners remain.
  const original=remainder[0];
  const pairOrbits=new Map();
  function canonicalPair(a,b) {
    // The two distinguished rows are marked; all other rows may permute.
    // Independent block labels and exchanging the two columns give the full invariant.
    const perms=['012','021','102','120','201','210'];
    let best;
    for (const left of perms) for (const right of perms) for (const swap of [false,true]) {
      const cells=Array.from(a,(x,i)=>swap?right[b[i]]+left[x]:left[x]+right[b[i]]);
      const code=cells.slice(0,2).sort().join('')+'|'+cells.slice(2).sort().join('');
      if (best===undefined || code<best) best=code;
    }
    return best;
  }
  for (const second of remainder.slice(1)) {
    const key=canonicalPair(original,second);
    if (!pairOrbits.has(key)) pairOrbits.set(key,second);
  }
  let deletionVisits=0;
  for (const second of pairOrbits.values()) {
    const audit=colorGraph(adjacency(remainder.filter(w=>w!==original && w!==second)),4);
    assert.equal(audit.colors,null);
    deletionVisits+=audit.visits;
  }
  return {status:'PASS',vertices:words.length,edges,coveredTwoBodyObservables:9*edges,
    chromaticNumber:5,properFourColorings:0,searchNodes:refutation.visits,
    fixedClique:refutation.fixedClique,vertexDeletionsFourColorable:canDelete.filter(Boolean).length,
    optimumSettings:9,coloringTemplateSettings:11,tenRowCandidates:ten.candidates,
    tenRowCompatiblePairs:ten.compatiblePairs,elevenRowFiveColumns:eleven.columns,
    fullPartitionGraphVertices:full.length,withoutOneStarVertices:remainder.length,
    withoutOneStarFourColorings:0,withoutOneStarSearchNodes:noStar.visits,
    twoFurtherDeletionsOrbits:pairOrbits.size,twoFurtherDeletionsSearchNodes:deletionVisits,
    minimumExceptionsOutsideEveryPairStarInAnyFiveColorClass:3};
}

if (require.main===module) console.log(JSON.stringify(verify(process.argv[2]||path.join(__dirname,'tomography_coloring_witness.json')),null,2));
module.exports={adjacency,colorGraph,partitions,verify};
