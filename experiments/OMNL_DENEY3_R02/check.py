"""Audit of the existing OMNL R01 prefix. Run with Python 3."""
import sys,csv
from pathlib import Path
from collections import Counter,defaultdict
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P/'../OMNL_DENEY3_R01'))
from run import canon,restrict,solve

def build(k):
    a=list(range(k+1,9*k+1))
    C=[(a[j],a[(j+1)%len(a)]) for j in range(len(a))]
    for i in range(k):
        for j in range(4):
            C.append((i+1 if j<2 else -(i+1),a[8*i+j],a[8*i+j+4]))
    return canon(C)

def choose(C):
    pos=Counter();neg=Counter();adj=defaultdict(set)
    for c in C:
        for l in c:
            (pos if l>0 else neg)[abs(l)]+=1<<max(0,3-len(c))
            adj[abs(l)].update(abs(t) for t in c if abs(t)!=abs(l))
    return max(adj,key=lambda v:(len(adj[v]),pos[v]+neg[v],abs(pos[v]-neg[v]),-v))

def main():
    rows=[]
    for k in range(1,13):
        C=build(k); states={C}; seen={C}
        for d in range(k):
            new=set()
            for c in states:
                assert all(len(cl)>=2 for cl in c)
                v=choose(c);assert v==d+1
                new.update((restrict(c,v),restrict(c,-v)))
            assert len(new)==2**(d+1) and not (seen&new)
            seen.update(new);states=new
        rows.append(dict(k=k,n=9*k,m=len(C),distinct_leaf_prefixes=len(states),prefix_states=len(seen)))
    with (P/'prefix.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    rows=[]
    for k in range(1,6):
        r=solve(9*k,build(k),limit=50000)
        rows.append(dict(k=k,n=9*k,status=r['status'],calls=r['calls'],cache_entries=r['cache_entries'],seconds=r['seconds']))
    with (P/'full.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
