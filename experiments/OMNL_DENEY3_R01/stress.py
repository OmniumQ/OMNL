from run import *
rng=random.Random(83012); rows=[];inputs=[];witnesses={}
for n in (40,48,64,80):
 for j in range(3):
  name=f'large_{n}_{j}';C=[[v*rng.choice((-1,1)) for v in rng.sample(range(1,n+1),3)] for _ in range(round(4.26*n))];inputs.append(dict(name=name,n=n,clauses=C))
  r=solve(n,C,limit=10000);witnesses[name]=r.pop('witness');rows.append(dict(name=name,n=n,m=len(C),**r));print(name,r['status'],r['calls'],r['seconds'],flush=True)
with (P/'stress.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(P/'stress_inputs.json').write_text(json.dumps(inputs));(P/'stress_witnesses.json').write_text(json.dumps(witnesses))
