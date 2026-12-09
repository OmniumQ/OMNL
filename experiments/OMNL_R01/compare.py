import run as r
import numpy as np, csv, json
from pathlib import Path
P=Path(__file__).parent
orig=r.sort_edges
levels=np.array([0,1,1,1,2,2,2]); edge_levels=[tuple(sorted((int(levels[u]),int(levels[v])),reverse=True)) for u,v in r.edges]
def select_order(policy):
 def f(t,x,K,k):
  order,calls=orig(t,x,K,k)
  if policy=='top':order=sorted(order,key=lambda j:edge_levels[j],reverse=True)
  elif policy=='bottom':order=sorted(order,key=lambda j:edge_levels[j])
  return order,calls
 return f
rows=[]; diffs=[]
for K in [-1,0,1]:
 for k in [1,10,100,1000]:
  for eps in [0,.05]:
   N=max(40,int(.4*k)); data={}
   for mode in ['sort','top','bottom']:
    r.sort_edges=select_order(mode)
    x,a,_=r.solve(K,k,eps,N,.01)
    y,b,_=r.solve(K,k,eps,2*N,.01)
    data[mode]=(x,y,a,b)
   ref=data['sort'][1];diffs.append(float(np.linalg.norm(data['top'][1]-data['bottom'][1])))
   for mode,(x,y,a,b) in data.items():
    rows.append(dict(K=K,k=k,eps=eps,mode=mode,N=N,refinement=float(np.linalg.norm(x-y)),same_grid_R05=float(np.linalg.norm(y-ref)),mean_modes=b['mean_modes'],rank1_steps=b['rank1_steps'],mode_switches=b['mode_switches'],key_calls=b['key_calls'],fine_steps=2*N,norm_balance=b['norm_balance'],cut=b['sum_cut'],seconds=b['seconds']))
with (P/'results.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
summary={}
for mode in ['sort','top','bottom']:
 s=[a for a in rows if a['mode']==mode];summary[mode]={ 'scenarios':len(s),'max_refinement':max(a['refinement'] for a in s),'mean_refinement':float(np.mean([a['refinement'] for a in s])),'max_difference_R05':max(a['same_grid_R05'] for a in s),'steps':sum(a['fine_steps'] for a in s),'keys':sum(a['key_calls'] for a in s),'seconds':sum(a['seconds'] for a in s),'max_norm_balance':max(a['norm_balance'] for a in s),'mean_modes':float(np.mean([a['mean_modes'] for a in s]))}
summary['comparison']={ 'top_lower_refinement_than_bottom_nonsymmetric':sum(rows[i+1]['refinement']<rows[i+2]['refinement'] for i in range(0,len(rows),3) if rows[i]['eps']>0),'top_bottom_max_same_grid':max(diffs)}
(P/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
