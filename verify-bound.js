'use strict';
// Integer-only certificate verifier. Run with node verify-bound.js
// No search files, optimizer, random choices or external packages are used.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const P = [[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]];

// Input G is an anticommutation graph on a subset of the bond labels.
// Necessary tests for it to be the line graph of a simple bipartite graph
// of maximum degree six with no two vertices having three common neighbors.
// Each vertex of G is one bond, carrying two endpoint references in ends.
function reconstruct(G) {
  const n=G.length;
  const adj=G.map(()=>Array(n).fill(false));
  for (let i=0;i<n;i++) for (const j of G[i]) adj[i][j]=true;
  const stars=[], ends=G.map(()=>[]), seen=new Set();
  for (let i=0;i<n;i++) for (const j of G[i]) if (j<i) {
    // All common neighbors of two incident bonds must be on their star.
    const S=[j,i,...G[i].filter(k=>adj[k][j])].sort((a,b)=>a-b);
    if (S.length>6) return null;
    const name=S.join(',');
    if (seen.has(name)) continue;
    seen.add(name);
    for (const a of S) for (const b of S) if (a!==b && !adj[a][b]) return null;
    for (const a of S) {
      ends[a].push(stars.length);
      if (ends[a].length>2) return null;
    }
    stars.push(S);
  }
  for (let i=0;i<n;i++) while (ends[i].length<2) {
    ends[i].push(stars.length);
    stars.push([i]);
  }
  const N=stars.map(()=>[]);
  for (const [x,y] of ends) {
    if (x===y || N[x].includes(y)) return null;
    N[x].push(y); N[y].push(x);
  }
  const color=[];
  for (let i=0;i<N.length;i++) if (!color[i]) {
    const todo=[i]; color[i]=1;
    while (todo.length) {
      const j=todo.pop();
      for (const k of N[j]) {
        if (color[k]===color[j]) return null;
        if (!color[k]) {color[k]=-color[j];todo.push(k);}
      }
    }
  }
  for (let i=0;i<N.length;i++) for (let j=0;j<i;j++)
    if (N[i].filter(x=>N[j].includes(x)).length>2) return null;
  return {stars,ends,G};
}

// At a given qubit a word [a,b,c] has axis a on that qubit,
// partner site b and partner axis c. b=c=0 means no partner.
function neighborhood(words) {
  const G=words.map(()=>[]);
  for (let i=0;i<words.length;i++) for (let j=0;j<i;j++) {
    const [a,b,c]=words[i], [x,y,z]=words[j];
    if ((a!==x)!==Boolean(b && b===y && c!==z)) {
      G[i].push(j);G[j].push(i);
    }
  }
  return reconstruct(G);
}

// For each partner, sort its nonempty axis classes. The entries of an axis
// class are the center letters on those bonds. Try all permutations at the
// center, and remove partner ordering by a final sort.
function canonical(words) {
  let best;
  for (const p of P) {
    const singles=[], parts=[];
    for (const [a,b,c] of words) {
      if (!b) singles.push(p[a-1]);
      else {
        parts[b]??=[]; parts[b][c]??=[];
        parts[b][c].push(p[a-1]);
      }
    }
    const key=singles.sort().join('')+'!'+parts.filter(Boolean).map(g=>
      g.filter(Boolean).map(w=>w.sort().join('')).sort().join('.')).sort().join('/');
    if (best===undefined || key<best) best=key;
  }
  return best;
}
function neighborhoods() {
  let layer=[[[1,0,0]],[[1,1,1]]];
  const sizes=[], all=[];
  while (layer.length) {
    sizes.push(layer.length);
    const next=new Map();
    for (const words of layer) {
      if (words.length>=2) all.push(words);
      const used=[0];
      for (const [,b,c] of words) used[b]=Math.max(used[b]||0,c);
      for (let a=1;a<=3;a++) for (let b=0;b<=used.length;b++) {
        const last=b ? Math.min((used[b]||0)+1,3) : 0;
        for (let c=b?1:0;c<=last;c++) {
          if (words.length===1 && words[0][0]===a) continue;
          if (words.filter(([x,y,z])=>a===x && b===y && c===z).length>=2) continue;
          const trial=[...words,[a,b,c]], name=canonical(trial);
          if (!next.has(name) && neighborhood(trial)) next.set(name,trial);
        }
      }
    }
    layer=[...next.values()];
  }
  return {sizes,all};
}

// A slot of a neighborhood represents all bonds using a specified partner.
function buildSlots(all) {
  const places=[],slots=[];
  for (const words of all) {
    const g={...neighborhood(words),words,slots:[]};
    // Singleton labels have all of their neighbors visible already.
    if (words.some((v,i)=>!v[1]&&!g.G[i].length)) continue;
    places.push(g);
    for (let k=1;k<=Math.max(...words.map(v=>v[1]));k++) {
      const core=[],arm=[],parts=[];
      for (let i=0;i<words.length;i++) {
        const b=words[i][1];
        if (b===k) core.push(i);
        else {arm.push(i);if (b&&!parts.includes(b)) parts.push(b);}
      }
      const slot={g,k,core,arm,parts,index:slots.length};
      g.slots.push(slot.index); slots.push(slot);
    }
  }
  return {places,slots};
}

// Join on the common group of two-qubit words. The two center axes
// can be renamed independently. Identical repeated words have identical
// neighborhoods, so match those ties in input order.
function joins(a,b,accept) {
  const e=a.g.words, f=b.g.words;
  if (a.core.length!==b.core.length) return;
  const matches=new Map();
  for (const p of P) for (const t of P) {
    const dst=b.core.map(i=>10*p[f[i][2]-1]+t[f[i][0]-1]);
    const m=a.core.map(i=>{
      const j=dst.indexOf(10*e[i][0]+e[i][2]);
      if (j>=0) dst[j]=-1;
      return j;
    });
    if (!m.includes(-1)) matches.set(m.join(','),m.map(i=>b.core[i]));
  }
  for (const match of matches.values()) {
    const n=e.length, index=Array(f.length);
    match.forEach((v,i)=>index[v]=a.core[i]);
    b.arm.forEach((v,i)=>index[v]=n+i);
    const G=a.g.G.map(row=>row.slice()).concat(b.arm.map(i=>b.g.G[i].map(j=>index[j])));
    for (const i of b.arm) for (const j of b.g.G[i])
      if (index[j]<n) G[index[j]].push(index[i]);
    // The full neighborhood of every shared word is now visible.
    if (a.core.some(i=>G[i].length===0)) continue;

    // Other partners of the two centers might coincide with one another.
    // Try all partial injections and relative axis names at each coincidence.
    const used=new Set();
    function visit(j) {
      if (j===b.parts.length) {accept(reconstruct(G)); return;}
      const y=b.parts[j];
      visit(j+1); // no coincidence for y
      for (const x of a.parts) if (!used.has(x)) {
        used.add(x);
        const seen=new Set();
        for (const p of P) {
          const edges=[];
          for (const i of a.arm) if (e[i][1]===x)
            for (const k of b.arm) if (f[k][1]===y && e[i][2]!==p[f[k][2]-1])
              edges.push([i,index[k]]);
          // Zero cross edges are covered by the no-coincidence branch.
          const key=edges.join(';');
          if (!edges.length || seen.has(key)) continue;
          seen.add(key);
          for (const [i,k] of edges) {G[i].push(k);G[k].push(i);}
          visit(j+1);
          for (const [i,k] of edges) {G[i].pop();G[k].pop();}
        }
        used.delete(x);
      }
    }
    visit(0);
  }
}

function degrees(g,indices) {
  const d=[0,0,0,0,0,0];
  for (const i of indices) for (const u of g.ends[i]) d[g.stars[u].length-1]++;
  return d;
}

function allLinks(slots) {
  const links=[];
  let tested=0,passed=0;
  for (const a of slots) for (const b of slots) if (a.index<=b.index) {
    const options=new Map();
    joins(a,b,g=>{
      tested++;
      if (g) {
        passed++;
        const d=degrees(g,a.core);
        options.set(d.join(','),d);
      }
    });
    for (const d of options.values()) links.push([a.index,b.index,d]);
  }
  return {links,tested,passed};
}

// Repeatedly discard a type if one of its slots cannot have a partner.
function prune(places,links) {
  const sizes=[];
  for (;;) {
    const used=new Set(links.flatMap(([i,j])=>[i,j]));
    const retained=places.filter(g=>g.slots.every(k=>used.has(k)));
    const live=new Set(retained.flatMap(g=>g.slots));
    const remaining=links.filter(([i,j])=>live.has(i)&&live.has(j));
    sizes.push([retained.length,remaining.length]);
    if (retained.length===places.length && remaining.length===links.length)
      return {places,links,sizes};
    places=retained;
    links=remaining;
  }
}

const charges=[-9,-3,1,3,3,1];
const cost=d=>d.reduce((s,n,i)=>s+n*charges[i],0);
for (let d=0;d<=6;d++) {
  const total=k=>k===0?0:k*charges[k-1];
  assert.equal(total(d)+total(6-d),6);
}
const {sizes,all}=neighborhoods();
const {places,slots}=buildSlots(all);
const {links,tested,passed}=allLinks(slots);
const live=prune(places,links);
console.log({sizes,types:places.length,slots:slots.length,tested,passed,
             links:links.length,pruning:live.sizes});
assert.deepEqual(sizes,[2,5,29,83,127,125,69,30,8,2,1]);
assert.deepEqual([slots.length,live.places.length,live.links.length],[917,389,8665]);

const x=JSON.parse(fs.readFileSync(path.join(__dirname,'certificate.json'),'utf8'));
assert(Array.isArray(x) && x.length===slots.length);
for (const z of x) assert(Number.isSafeInteger(z) && Math.abs(z)<=100);
let tightTypes=0,tightLinks=0;
for (const g of live.places) {
  const I=g.words.flatMap((w,i)=>w[1]?[]:[i]);
  const total=cost(degrees(g,I))+g.slots.reduce((s,k)=>s+x[k],0);
  assert(total<=6,'Excess charge on type '+canonical(g.words));
  if (total===6) tightTypes++;
}
for (const [i,j,d] of live.links) {
  const slack=x[i]+x[j]-cost(d);
  assert(slack>=0,'Underfunded pair '+i+','+j);
  if (!slack) tightLinks++;
}
console.log('PASS. All splits, all surviving types and links certified.',{tightTypes,tightLinks});

// The optional cross-check uses only the ordered representatives and results.
module.exports = {all, places, slots, links, live};

// Second certificate, the degree-only inequality, scaled by six.
const y=JSON.parse(fs.readFileSync(path.join(__dirname,'structure.json'),'utf8'));
assert(Array.isArray(y) && y.length===slots.length);
for (const z of y) assert(Number.isSafeInteger(z) && Math.abs(z)<=200);
const coeff=[-30,-12,0,6,6,0];
const value=d=>d.reduce((s,n,i)=>s+n*coeff[i],0);
const w=d=>d===0?0:d*coeff[d-1];
for (let d=0;d<=6;d++) {
  assert.equal(w(d)+w(6-d),0);
  if (d) assert(w(d-1)-w(d)>=-24);
}
let exactTypes=0,exactLinks=0;
for (const g of live.places) {
  const I=g.words.flatMap((w,i)=>w[1]?[]:[i]);
  const s=value(degrees(g,I))+g.slots.reduce((t,k)=>t+y[k],0);
  assert(s<=0,'Degree inequality failed at '+canonical(g.words));
  if (!s) exactTypes++;
}
for (const [i,j,d] of live.links) {
  const delta=y[i]+y[j]-value(d);
  assert(delta>=0,'Degree inequality failed at '+i+','+j);
  if (!delta) exactLinks++;
}
console.log('PASS. Degree inequality certified.',{exactTypes,exactLinks});

// Equality in the degree inequality forces every local test to be tight.
const equal=prune(live.places.filter(g=>{
  const I=g.words.flatMap((w,i)=>w[1]?[]:[i]);
  return value(degrees(g,I))+g.slots.reduce((t,k)=>t+y[k],0)===0;
}), live.links.filter(([i,j,d])=>y[i]+y[j]===value(d)));
const loads=equal.places.map(g=>g.words.length+g.words.filter(w=>!w[1]).length);
assert.deepEqual([equal.places.length,equal.links.length],[12,73]);
assert(Math.max(...loads)<=6);
console.log('PASS. Equality case.',{pruning:equal.sizes,loads});

// Third certificate, robust to omitted edges, scaled by forty.
const z=JSON.parse(fs.readFileSync(path.join(__dirname,'partial.json'),'utf8'));
assert(Array.isArray(z) && z.length===slots.length);
for (const v of z) assert(Number.isSafeInteger(v) && Math.abs(v)<=500);
const partial=[0,30,40,45,48,40];
const partialCost=d=>d.reduce((s,n,i)=>s+n*partial[i],0);
const amount=d=>d===0?0:d*partial[d-1];
for (let i=0;i<=6;i++) for (let j=0;j<=6-i;j++)
  assert(amount(i)+amount(j)>=240-60*(6-i-j));
let sharpTypes=0,sharpLinks=0;
for (const g of live.places) {
  const I=g.words.flatMap((w,i)=>w[1]?[]:[i]);
  const s=partialCost(degrees(g,I))+g.slots.reduce((t,k)=>t+z[k],0);
  assert(s<=240,'Partial bound failed at '+canonical(g.words));
  if (s===240) sharpTypes++;
}
for (const [i,j,d] of live.links) {
  const delta=z[i]+z[j]-partialCost(d);
  assert(delta>=0,'Partial bound failed at '+i+','+j);
  if (!delta) sharpLinks++;
}
console.log('PASS. Partial bound certified.',{sharpTypes,sharpLinks});
