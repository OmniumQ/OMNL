import csv,json,random,time,math
from pathlib import Path
from collections import Counter,defaultdict
P=Path(__file__).parent
# Source ring Z[E]/(E^2-1): coefficients are even/odd satisfying counts.
def add(a,b): return a[0]+b[0],a[1]+b[1]
def sub(a,b): return a[0]-b[0],a[1]-b[1]
def mul(a,b): return a[0]*b[0]+a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def half(a):
 assert all(x%2==0 for x in a)
 return a[0]//2,a[1]//2
ZERO=(0,0); ONE=(1,0); E=(0,1)
def canon(C):
 return tuple(sorted(set(tuple(sorted(set(c))) for c in C if not any(-x in c for x in c)),key=lambda c:(len(c),c)))
def restrict(C,l): return canon(tuple(x for x in c if x!=-l) for c in C if l not in c)
def solve(n,clauses,limit=100000):
 st=Counter();cache={};max_depth=0
 def rec(C,V,depth=0):
  nonlocal max_depth
  st['calls']+=1;max_depth=max(max_depth,depth)
  if st['calls']>limit: raise TimeoutError('call budget')
  if C and not C[0]: st['zero_prunes']+=1;return ZERO,None
  # Unit constraint feedback: exact forced activation, not heuristic pruning.
  forced={};shift=ONE
  while C and len(C[0])==1:
   l=C[0][0];v=abs(l);forced[v]=int(l>0);V=V-{v};shift=mul(shift,E if l>0 else ONE);st['products']+=1;st['forced']+=1
   C=restrict(C,l);st['restrictions']+=1
   if C and not C[0]:st['zero_prunes']+=1;return ZERO,None
  used=frozenset(abs(l) for c in C for l in c);free=V-used
  if free:st['free_variables']+=len(free)
  def finish(a,w):
   if a==ZERO:return ZERO,None
   # (1+E)^k = 2^(k-1)(1+E) for k>0
   if free:a=mul(a,(1<<(len(free)-1),)*2);st['products']+=1
   a=mul(a,shift);st['products']+=1
   return a,{**w,**forced,**{v:0 for v in free}}
  if not C:return finish(ONE,{})
  if C in cache:st['cache_hits']+=1;return finish(*cache[C])
  # Global connected components determine exact tensor factorization.
  parent={v:v for v in used}
  def root(v):
   while v!=parent[v]:parent[v]=parent[parent[v]];v=parent[v]
   return v
  for c in C:
   for l in c[1:]:parent[root(abs(l))]=root(abs(c[0]))
  comps=defaultdict(list)
  for c in C:comps[root(abs(c[0]))].append(c)
  if len(comps)>1:
   st['component_splits']+=1;st['components']+=len(comps);a=ONE;w={}
   # small components first; an exact zero makes other components unnecessary
   for part in sorted(comps.values(),key=lambda p:(len(p),p)):
    b,u=rec(tuple(part),frozenset(abs(l) for c in part for l in c),depth+1)
    a=mul(a,b);st['products']+=1
    if a==ZERO:w=None;st['component_zero_prunes']+=1;break
    w.update(u)
  else:
   # Dynamic ONL-SORT-inspired key: global connectivity, short clauses, signed imbalance.
   pos=Counter();neg=Counter();adj=defaultdict(set)
   for c in C:
    for l in c:
     (pos if l>0 else neg)[abs(l)]+=1<<(max(0,3-len(c)))
     adj[abs(l)].update(abs(k) for k in c if abs(k)!=abs(l))
   st['key_evals']+=len(used)
   v=max(used,key=lambda v:(len(adj[v]),pos[v]+neg[v],abs(pos[v]-neg[v]),-v));st['branches']+=1
   first=int(pos[v]>=neg[v]);bs={};ws={}
   for bit in (first,1-first):
    b,w=rec(restrict(C,v if bit else -v),used-{v},depth+1);st['restrictions']+=1
    bs[bit]=mul(b,E if bit else ONE);st['products']+=1;ws[bit]=w
   # Three-point intermediate representation: negative, source sum, positive;
   # retain directional difference; exact division by 2 to reconstruct.
   a=add(bs[0],bs[1]);d=sub(bs[1],bs[0]);st['additions']+=1;st['subtractions']+=1
   assert half(sub(a,d))==bs[0] and half(add(a,d))==bs[1];st['divisions']+=4;st['recovery_checks']+=1
   b=next((b for b in (first,1-first) if bs[b]!=ZERO),None)
   w=None if b is None else {**ws[b],v:b}
  cache[C]=(a,w);return finish(a,w)
 start=time.perf_counter()
 try:
  a,w=rec(canon(clauses),frozenset(range(1,n+1)))
  assert w is None if a==ZERO else len(w)==n and all(any(w[abs(l)]==int(l>0) for l in c) for c in clauses)
  status='UNSAT' if a==ZERO else 'SAT'
 except TimeoutError:a=(None,None);w=None;status='UNKNOWN'
 return dict(status=status,even=a[0],odd=a[1],count=None if a[0] is None else sum(a),witness=w,seconds=time.perf_counter()-start,cache_entries=len(cache),max_depth=max_depth,**{k:st[k] for k in ['calls','branches','forced','zero_prunes','free_variables','component_splits','components','component_zero_prunes','cache_hits','key_evals','restrictions','products','additions','subtractions','divisions','recovery_checks']})
def main():
 old={r['name']:r for r in csv.DictReader((P/'sources/cases.csv').open())};cases=json.loads((P/'sources/inputs.json').read_text());rng=random.Random(20261208)
 for n in (16,20,24,28,32):
  for j in range(5):cases.append(dict(name=f'stress_{n}_{j}',n=n,clauses=[[v*rng.choice((-1,1)) for v in rng.sample(range(1,n+1),3)] for _ in range(round(4.26*n))]))
 rows=[];witnesses={}
 for c in cases:
  r=solve(c['n'],c['clauses']);name=c['name'];witnesses[name]=r.pop('witness');ref=old.get(name);match=None if not ref else r['even']==int(ref['even_sat']) and r['odd']==int(ref['odd_sat']);assert match is not False
  rows.append(dict(name=name,n=c['n'],m=len(c['clauses']),archived_match=match,**r));print(name,r['status'],r['count'],r['calls'],r['branches'],r['component_splits'],flush=True)
 with (P/'results.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 (P/'witnesses.json').write_text(json.dumps(witnesses));(P/'inputs.json').write_text(json.dumps(cases));
 for group,rs in [('archive',rows[:44]),('stress',rows[44:])]:
  print(group,len(rs),Counter(r['status'] for r in rs),{k:sum(r[k] for r in rs) for k in ['calls','branches','forced','zero_prunes','free_variables','component_splits','cache_hits','key_evals','recovery_checks']})
 for n in (16,20,24,28,32):
  rr=[r for r in rows[44:] if r['n']==n];print('size',n,'calls',min(r['calls'] for r in rr),max(r['calls'] for r in rr),'median',sorted(r['calls'] for r in rr)[2])
if __name__=='__main__':main()
