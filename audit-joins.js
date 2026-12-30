'use strict';
// Recompute the qubit types. Then use the original order for the certificate.
const assert=require('node:assert/strict');
const ref=require('./verify-bound.js');
const x=require('./certificate.json');
const axes=[1,2,3], perms=[];
for(const a of axes) for(const b of axes) if(a!==b) perms.push([0,a,b,6-a-b]);
const cost=d=>d.reduce((s,n,i)=>s+n*[-9,-3,1,3,3,1][i],0);

// Direct Pauli parity on vectors of axis numbers. Each bond's open
// neighborhood has at most two components, both cliques. Adding the bond
// to such a component gives a bit mask identifying one endpoint.
function check(words,full) {
  const n=words.length;
  assert(n<31);
  const adj=new Int32Array(n);
  for(let i=0;i<n;i++) for(let j=0;j<i;j++) {
    let parity=0;
    for(let k=0;k<words[i].length;k++) {
      const a=words[i][k], b=words[j][k];
      if(a && b && a!==b) parity^=1;
    }
    if(parity) { adj[i]|=1<<j; adj[j]|=1<<i; }
  }
  const ends=[], graph=new Map();
  let leaf=0;
  for(let i=0;i<n;i++) {
    let left=adj[i];
    if(!left && full[i]) return;
    const pair=[];
    while(left) {
      if(pair.length===2) return;
      const seed=31-Math.clz32(left);
      const component=(1<<seed)|(adj[seed]&adj[i]);
      if(component&~left) return;
      let size=1;
      for(let bits=component;bits;bits&=bits-1) {
        const k=31-Math.clz32(bits&-bits);
        if(++size>6 || ((adj[k]&adj[i])|(1<<k))!==component) return;
      }
      pair.push(component|(1<<i));
      left&=~component;
    }
    while(pair.length<2) pair.push(--leaf);
    if(full[i]) ends.push(...pair);
    for(const a of pair) if(!graph.has(a)) graph.set(a,new Set());
    const [a,b]=pair;
    if(graph.get(a).has(b)) return;
    graph.get(a).add(b);
    graph.get(b).add(a);
  }
  const labels=new Map();
  for(const [a,neigh] of graph) {
    if(!labels.has(a)) {
      const queue=[a];
      labels.set(a,true);
      for(const u of queue) for(const v of graph.get(u)) {
        if(labels.get(u)===labels.get(v)) return;
        if(!labels.has(v)) { queue.push(v); labels.set(v,!labels.get(u)); }
      }
    }
    const via=new Map();
    for(const v of neigh) for(const w of graph.get(v)) if(w!==a) {
      const count=(via.get(w)||0)+1;
      if(count>2) return;
      via.set(w,count);
    }
  }
  const d=[0,0,0,0,0,0];
  for(const e of ends) d[graph.get(e).size-1]++;
  return d;
}
function vec([a,b,c]) {
  const w=[a];
  if(b) w[b]=c;
  return w;
}
// Encode each partner by the sorted columns of a 3 by 3
// multiplicity matrix. Digits never exceed two. Single-site words
// give a separate column. Try all permutations of the center axes.
function code(words) {
  const keys=[];
  for(const p of perms) {
    const blocks=[];
    let singles=0;
    for(const w of words) {
      const unit=10**(p[w[0]]-1);
      if(w.length===1) singles+=unit;
      else {
        const k=w.length-1;
        blocks[k]??=[0,0,0];
        blocks[k][w[k]-1]+=unit;
      }
    }
    keys.push(singles+'|'+blocks.slice(1).map(z=>z.sort().join(',')).sort().join(';'));
  }
  return keys.sort()[0];
}
// Enumerate all axis choices, including unused axes at existing partners.
function independentTypes() {
  const valid=new Set(), places=new Set(), seen=new Set(), sizes=[];
  let layer=[[]];
  while(layer.length) {
    const next=[];
    for(const words of layer) {
      const last=Math.max(1,...words.map(w=>w.length));
      for(const a of axes) for(let b=0;b<=last;b++) for(const c of b?axes:[0]) {
        const w=vec([a,b,c]);
        if(words.length===1 && words[0][0]===a) continue;
        if(words.filter(t=>String(t)===String(w)).length>=2) continue;
        const trial=words.concat([w]), key=code(trial);
        if(seen.has(key)) continue;
        seen.add(key);
        if(!check(trial,[])) continue;
        if(words.length) {
          valid.add(key);
          if(check(trial,trial.map(t=>t.length===1))) places.add(key);
        }
        next.push(trial);
      }
    }
    if(next.length) sizes.push(next.length);
    layer=next;
  }
  console.log('Recomputed neighborhood counts',sizes);
  assert.deepEqual(valid,new Set(ref.all.map(g=>code(g.map(vec)))));
  assert.equal(valid.size,ref.all.length);
  assert.deepEqual(places,new Set(ref.places.map(g=>code(g.words.map(vec)))));
  assert.equal(places.size,ref.places.length);
}
independentTypes();
const slots=[], places=[];
for(const g of ref.places) {
  const words=g.words.map(vec);
  let charge=cost(check(words,words.map(t=>t.length===1)));
  const count=Math.max(...words.map(w=>w.length))-1;
  const ids=[];
  for(let k=1;k<=count;k++) {
    const id=slots.length;
    assert.equal(ref.slots[id].g,g);
    assert.equal(ref.slots[id].k,k);
    const group=words.filter(w=>w[k]);
    const others=words.filter(w=>!w[k]);
    const parts=[];
    for(let i=1;i<=count;i++) if(i!==k) parts.push(i);
    slots.push({id,words,k,group,others,parts,count});
    ids.push(id);
    charge+=x[id];
  }
  places.push({ids,charge});
}
assert.equal(slots.length,x.length);

// A's center is coordinate 0, B's center is coordinate A.k.
// Shared words have a 3 by 3 count matrix. Test agreement up to
// permuting its rows by sorting them, while trying all B axis choices.
function rows(group,r,c,p) {
  const sums=[0,0,0,0];
  for(const w of group) sums[w[r]]+=10**p[w[c]];
  return sums.sort().join();
}
const links=new Set();
let checked=0;
function pair(A,B) {
  if(A.group.length!==B.group.length) return;
  const target=rows(A.group,0,A.k,perms[0]);
  const full=A.words.map(w=>!!w[A.k]);
  const found=new Set();
  for(const p of perms) {
    if(target!==rows(B.group,B.k,0,p)) continue;
    const image=B.others.map(w=>p[w[0]]);
    if(found.has(image.join())) continue;
    found.add(image.join());
    const partial=B.others.map((w,i)=>{
      const u=[];
      u[A.k]=image[i];
      return u;
    });
    function assign(t,free) {
      if(t===B.parts.length) {
        checked++;
        const d=check(A.words.concat(partial),full);
        if(d) links.add([A.id,B.id,...d].join());
        return;
      }
      const y=B.parts[t];
      const usedAxes=new Set(B.others.map(w=>w[y]).filter(Boolean));
      for(const z of [...free,A.count+y]) {
        const usedHere=new Set();
        for(const q of perms) {
          const key=Array.from(usedAxes,a=>q[a]).join();
          if(usedHere.has(key)) continue;
          usedHere.add(key);
          for(let i=0;i<partial.length;i++) partial[i][z]=q[B.others[i][y]];
          assign(t+1,free.filter(j=>j!==z));
          for(const w of partial) w[z]=0;
          if(z>A.count) break;
        }
      }
    }
    assign(0,A.parts);
  }
}
for(const A of slots) for(let j=A.id;j<slots.length;j++) pair(A,slots[j]);
console.log('Independent join trials',checked,'distinct links',links.size);
const expected=new Set(ref.links.map(a=>a.join()));
for(const l of links) assert(expected.has(l),l);
for(const l of expected) assert(links.has(l),l);
let valid=new Set(slots.map(a=>a.id));
let changed=true;
while(changed) {
  changed=false;
  const paired=new Set();
  for(const l of links) {
    const [a,b]=l.split(',').map(Number);
    if(valid.has(a)&&valid.has(b)) { paired.add(a); paired.add(b); }
  }
  for(const {ids} of places) if(ids.some(i=>!paired.has(i))) {
    for(const i of ids) if(valid.delete(i)) changed=true;
  }
}
let retained=0,nlinks=0;
for(const {ids,charge} of places) if(ids.every(i=>valid.has(i))) {
  assert(charge<=6);
  retained++;
}
for(const l of links) {
  const [a,b,...d]=l.split(',').map(Number);
  if(valid.has(a)&&valid.has(b)) {
    assert(x[a]+x[b]>=cost(d));
    nlinks++;
  }
}
assert.equal(ref.live.places.length,retained);
assert.equal(ref.live.links.length,nlinks);
console.log('Join and charge cross-check passed',{retained,nlinks});
// Validate both further tables against the independently reconstructed graphs.
for (const [table,coeff,budget] of [
  [require('./structure.json'),[-30,-12,0,6,6,0],0],
  [require('./partial.json'),[0,30,40,45,48,40],240]
]) {
  const value=d=>d.reduce((acc,count,i)=>acc+count*coeff[i],0);
  let exactNodes=0,exactPairs=0;
  assert.equal(table.length,slots.length);
  assert(table.every(v=>Number.isSafeInteger(v)&&Math.abs(v)<1000));
  for (const [j,{ids}] of places.entries()) if (ids.every(i=>valid.has(i))) {
    const words=ref.places[j].words.map(vec);
    const d=check(words,words.map(t=>t.length===1));
    const total=value(d)+ids.reduce((sum,k)=>sum+table[k],0);
    assert(total<=budget);
    if (total===budget) exactNodes++;
  }
  for(const record of links) {
    const [a,b,...d]=record.split(',').map(Number);
    if (valid.has(a)&&valid.has(b)) {
      const left=table[a]+table[b];
      assert(left>=value(d));
      if (left===value(d)) exactPairs++;
    }
  }
  assert.deepEqual([exactNodes,exactPairs],budget===0?[249,2945]:[184,4837]);
  console.log('Additional table cross-check passed',{budget,exactNodes,exactPairs});
}
