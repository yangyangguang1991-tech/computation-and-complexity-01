'use strict';
// All scores below are integers, scaled by a power of 4.
// The largest score before scaling is at most 5 * 8, and p <= 3.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const {verify} = require('./verify_graph_entropy.cjs');

function vertexSubsets(vertexCount, edges) {
  const sets = [];
  for (let mask = 0; mask < 2 ** vertexCount; mask++) {
    if (edges.some(([i, j]) => (mask & 2 ** i) && (mask & 2 ** j))) continue;
    const picked = Array.from({length:vertexCount}, (_, i) => Boolean(mask & 2 ** i));
    const residual = picked.map(selected => !selected);
    for (const [i, j] of edges) {
      if (picked[i]) residual[j] = false;
      if (picked[j]) residual[i] = false;
    }
    sets.push({picked, residual});
  }
  return sets;
}

function evaluateGrid(vertexCount, edges, weights, p) {
  let best = 0, feasible = 0;
  for (let code = 0; code < 5 ** vertexCount; code++) {
    let rest = code;
    const x = Array.from({length:vertexCount}, () => {
      const digit = rest % 5;
      rest = Math.floor(rest / 5);
      return digit;
    });
    if (edges.some(([i,j]) => x[i]+x[j]>4)) continue;
    const score = weights.reduce((total,w,i) => total + w*x[i]**p, 0);
    best = Math.max(best,score);
    feasible++;
  }
  return {best, feasible};
}

function checkGraph(vertexCount, edges, stats) {
  const sets = vertexSubsets(vertexCount, edges);
  // Direct quartile-grid maximization includes every half-integral point and
  // non-half-integral feasible points, separately from the residual-set formula.
  for (const weights of [Array(vertexCount).fill(1),
                         Array.from({length:vertexCount}, (_,i)=>(7*i+edges.length)%9)]) {
    for (const p of [1,2,3]) {
      const grid = evaluateGrid(vertexCount,edges,weights,p);
      const formula = Math.max(...sets.map(({picked,residual}) =>
        weights.reduce((total,w,i)=>total+w*(picked[i]?4**p:residual[i]?2**p:0),0)));
      assert.equal(grid.best,formula);
      if (2**p >= vertexCount) {
        const alpha = Math.max(...sets.map(({picked}) =>
          weights.reduce((total,w,i)=>total+(picked[i]?w:0),0)));
        assert.equal(grid.best,4**p*alpha);
        stats.universalCutoffChecks++;
      }
      stats.weightAndPowerChecks++;
      stats.feasiblePointEvaluations += grid.feasible;
    }
  }
  stats.graphs++;
}

function checkLineGraphComplements() {
  let graphs=0, intersectingFamilies=0;
  for(let n=2;n<=5;n++) {
    const pairs=[];
    for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) pairs.push([i,j]);
    for(let mask=1;mask<2**pairs.length;mask++) {
      const edges=pairs.filter((_,i)=>mask & 2**i);
      const weights=edges.map(([i,j])=>(i*7+j*5+mask)%11);
      const stars=Array(n).fill(0);
      const byPair=new Map();
      edges.forEach(([i,j],index)=>{
        stars[i]+=weights[index];stars[j]+=weights[index];
        byPair.set(i*n+j,weights[index]);
      });
      let predicted=Math.max(...stars);
      for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) for(let k=j+1;k<n;k++) {
        const triangle=[i*n+j,i*n+k,j*n+k];
        if(triangle.every(e=>byPair.has(e)))
          predicted=Math.max(predicted,triangle.reduce((s,e)=>s+byPair.get(e),0));
      }
      let best=0;
      for(let bits=0;bits<2**edges.length;bits++) {
        const picked=edges.filter((_,i)=>bits & 2**i);
        if(!picked.every(a=>picked.every(b=>a.some(v=>b.includes(v))))) continue;
        intersectingFamilies++;
        best=Math.max(best,weights.reduce((s,w,i)=>s+((bits & 2**i)?w:0),0));
      }
      assert.equal(best,predicted);
      graphs++;
    }
  }
  return {graphs,intersectingFamilies,largestRootGraphVertices:5};
}

function run() {
  const stats = {graphs:0, weightAndPowerChecks:0, feasiblePointEvaluations:0,
    universalCutoffChecks:0};
  for (let n=1; n<=4; n++) {
    const pairs=[];
    for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) pairs.push([i,j]);
    for(let mask=0;mask<2**pairs.length;mask++)
      checkGraph(n,pairs.filter((_,i)=>mask & 2**i),stats);
  }
  // Cycles and cliques give tractable, different sharpness witnesses.
  for(const cyclic of [true,false]) {
    const edges=[];
    for(let i=0;i<5;i++) for(let j=i+1;j<5;j++)
      if(!cyclic || j===i+1 || (i===0 && j===4)) edges.push([i,j]);
    checkGraph(5,edges,stats);
    for(const p of [1,2,3]) {
      const alpha=cyclic?2:1;
      assert.equal(evaluateGrid(5,edges,Array(5).fill(1),p).best,
        Math.max(4**p*alpha,5*2**p));
    }
  }
  const anti=verify().quantumObstruction;
  assert.equal(anti.squaredExpectationSum,'212440314/101465329');
  const weights=anti.expectationNumerators.map(BigInt);
  const norm=BigInt(anti.stateNormSquared);
  const fourth=weights.reduce((total,x)=>total+x**4n,0n);
  assert(fourth<=2n*norm**4n);
  const third=weights.reduce((total,x)=>total+(x<0n?-x:x)**3n,0n);
  assert(third<=2n*norm**3n);
  const absolute=weights.map(x=>x<0n?-x:x);
  const least=absolute.reduce((a,b)=>a<b?a:b);
  const squareSum=absolute.reduce((sum,x)=>sum+x*x,0n);
  // (min |mu|)^(1/14) * sum |mu|^2 > 2, without floating powers.
  assert(least*squareSum**14n > norm*(2n*norm**2n)**14n);
  // Squaring the cubic-moment test for the sole fractional generator
  // m^(-3/2) * 1 removes all square roots.
  for(let m=2n;m<=1000n;m++) assert(4n*m**3n >= (2n*m+1n)**2n);
  const edges=[];
  for(let i=0;i<7;i++) for(let j=i+1;j<7;j++)
    if(j-i!==1 && j-i!==6) edges.push([i,j]);
  const stable=vertexSubsets(7,edges);
  assert.equal(Math.max(...stable.map(s=>s.picked.filter(Boolean).length)),2);
  const coverage=Array(7).fill(0);
  for(let i=0;i<7;i++){
    const j=(i+1)%7;
    assert(stable.some(s=>s.picked[i] && s.picked[j]));
    coverage[i]++;coverage[j]++;
  }
  assert(coverage.every(x=>x===2));
  return {status:'PASS', arithmetic:'exact integer quartile grids; BigInt Pauli tensors',
    ...stats,lineGraphComplements:checkLineGraphComplements(),oddAntiholeCubicGeneratorCases:999,antiHeptagon:{fractionalChromatic:'7/2',alpha:2,smallestAllWeightEvenPower:4,smallestAllWeightPositiveIntegerPower:3,
      absolutePowerFailureAt:'29/14',minimumAbsoluteMeanNumerator:String(least),sameStateThirdAbsolutePowerNumerator:String(third),sameStateThirdAbsolutePowerDenominator:String(norm**3n),
      secondPowerWitness:anti.squaredExpectationSum,
      sameStateFourthPowerNumerator:String(fourth),sameStateFourthPowerDenominator:String(norm**4n)},
    scope:'Finite software checks. General cutoff and sharp edge-relaxation formula follow from the analytic proof.'};
}
if(require.main===module) {
  const result=run();
  fs.writeFileSync(path.join(__dirname,'finite_pauli_power_checks.json'),JSON.stringify(result,null,2));
  console.log(JSON.stringify(result));
}
module.exports={run};
