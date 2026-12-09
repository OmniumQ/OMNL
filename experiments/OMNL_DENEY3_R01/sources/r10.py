import itertools as I,random,math,csv,json,time
from collections import Counter
from pathlib import Path
import numpy as np
P=Path(__file__).parent;rng=random.Random(3010)
def add(a,b,s=1,p=0):
 c=a.copy()
 for k,v in b.items():
  v=c.get(k,0)+s*v;v=v%p if p else v
  if v:c[k]=v
  else:c.pop(k,None)
 return c
def mul(a,b,t,p,st):
 c={};st['products']+=len(a)*len(b)
 for (e,i),v in a.items():
  for (f,j),w in b.items():
   k=e+f,(i+j)%2;c[k]=c.get(k,0)+v*w*(t if i+j==2 else 1)
 return {k:(v%p if p else v) for k,v in c.items() if (v%p if p else v)}
def energy(x,C):return sum(not any(x[abs(l)-1]==int(l>0) for l in c) for c in C)
def solve(n,C,t=1,p=0,adaptive=True,record=False,scalar=False):
 start=time.perf_counter();fs=[];left=set(range(n));logs=[];st=dict(products=0,rows=0,width=0,peak=0,record=0,splits=0)
 for c in C:
  sc=tuple(sorted({abs(l)-1 for l in c}));tab={}
  for a in I.product((0,1),repeat=len(sc)):
   d=dict(zip(sc,a));tab[a]={(int(not any(d[abs(l)-1]==int(l>0) for l in c)),0):1}
  fs.append((sc,tab))
 for v in left:fs.append(((v,),{(0,):{(0,0):1},(1,):{(0,0 if scalar else 1):1}}))
 while left:
  def key(v):return len(set().union(*(s for s,tab in fs if v in s))),v
  v=min(left,key=key) if adaptive else min(left);bucket=[f for f in fs if v in f[0]];fs=[f for f in fs if v not in f[0]]
  sc=tuple(sorted(set().union(*(s for s,tab in bucket))-{v}));w=len(sc);st['width']=max(st['width'],w)
  if w>11:return None,dict(st,limit=True,seconds=time.perf_counter()-start),None
  out={};log={}
  for a in I.product((0,1),repeat=w):
   d=dict(zip(sc,a));bs=[]
   for bit in (0,1):
    d[v]=bit;b={(0,0):1}
    for s,tab in bucket:b=mul(b,tab[tuple(d[u] for u in s)],t,p,st)
    bs.append(b);st['rows']+=1
   b0,b1=bs;s=add(b0,b1,p=p);out[a]=s
   if record:
    diff=add(b0,b1,-1);q0=add(s,diff);q1=add(s,diff,-1)
    assert all(v%2==0 for v in list(q0.values())+list(q1.values()))
    assert {k:v//2 for k,v in q0.items()}==b0 and {k:v//2 for k,v in q1.items()}==b1
    st['splits']+=1;st['record']+=len(s)+len(diff);log[a]=(s,diff)
  if record:logs.append((v,sc,log))
  fs.append((sc,out));left.remove(v);st['peak']=max(st['peak'],sum(len(a) for _,tab in fs for a in tab.values()))
 h={(0,0):1}
 for _,tab in fs:h=mul(h,tab[()],t,p,st)
 x=None
 if record:
  d={}
  for v,sc,log in reversed(logs):
   s,diff=log[tuple(d[u] for u in sc)];bs=[add(s,diff),add(s,diff,-1)]
   d[v]=min(range(2),key=lambda b:min((e for (e,i),c in bs[b].items() if c>0),default=math.inf))
  x=[d[i] for i in range(n)]
 return h,dict(st,limit=False,seconds=time.perf_counter()-start),x
def reduce(h,t,p=0):
 r=Counter()
 for (e,k),v in h.items():r[e,k%2]+=v*t**(k//2)
 return {k:(v%p if p else v) for k,v in r.items() if (v%p if p else v)}
def rank(A,p):
 A=[[v%p for v in row] for row in A];r=0
 for j in range(len(A[0])):
  i=next((i for i in range(r,len(A)) if A[i][j]),None)
  if i is None:continue
  A[i],A[r]=A[r],A[i];inv=pow(A[r][j],-1,p);A[r]=[v*inv%p for v in A[r]]
  for i in range(r+1,len(A)):
   v=A[i][j]
   if v:A[i]=[(a-v*b)%p for a,b in zip(A[i],A[r])]
  r+=1
  if r==len(A):break
 return r
def rankdiff(g,m,p):
 mu=[sum(v*pow(e,k,p) for e,v in g.items())%p for k in range(2*m+2)]
 return rank([[mu[i+j] for j in range(m+1)] for i in range(m+1)],p)-rank([[mu[i+j+1] for j in range(m+1)] for i in range(m+1)],p)
def primes(m,n):
 ps=[];prod=1;p=max(2,m+1)
 while prod<=2**n:
  if all(p%i for i in range(2,math.isqrt(p)+1)):ps.append(p);prod*=p
  p+=1
 return ps
def write(name,rows):
 with (P/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
 cases=[]
 for n in (6,8,10,12):
  for j in range(6):
   m=round((3,4.26,5.5)[j%3]*n);C=[tuple((v+1)*rng.choice((-1,1)) for v in rng.sample(range(n),3)) for _ in range(m)];cases.append((f'random_{n}_{j}',n,C,'random'))
 cases += [('one_clause',3,[(1,2,3)],'special'),('full_unsat',3,list(I.product(*[(i,-i) for i in (1,2,3)])),'special'),('unique',8,[(i,) for i in range(1,9)],'special'),('free',4,[],'special'),('cancel',2,[(1,-2),(-1,2)],'special')]
 for n in (20,50,100):
  cases.append((f'chain_{n}',n,[(i,i+1,i+2) for i in range(1,n-1)],'chain'))
  C=[(i,-i-1) for i in range(1,n)]+[(-i,i+1) for i in range(1,n)]
  cases.append((f'equality_{n}',n,C,'equality'))
  for u in (False,True):cases.append((f'cycle_{n}_{u}',n,C+([(n,1),(-n,-1)] if u else [(n,-1),(-n,1)]),'cycle'))
 for n in (10,12,16):cases.append((f'star_{n}',n,[(1,i) for i in range(2,n+1)],'star'))
 rows=[];conditions=[];quantum=[];modrows=[];inputs=[];maxqerr=0.;maxfourier=0.;miss={t:0 for t in (-2,-1,0,1,2)}
 for name,n,C,family in cases:
  inputs.append(dict(name=name,n=n,clauses=C));h,s,x=solve(n,C,record=True);g=Counter()
  for (e,i),v in h.items():g[e]+=v
  assert sum(g.values())==2**n;M=g[0];emin=min(e for e in g if g[e]);assert energy(x,C)==emin
  if n<=12:
   b=Counter((energy(x,C),sum(x)) for x in I.product((0,1),repeat=n));assert reduce(b,1)==h
   for t in miss:
    a,_,_=solve(n,C,t=t);assert a==reduce(b,t);a0=a.get((0,0),0);b0=a.get((0,1),0);bad=bool(M and not (a0 or b0));miss[t]+=bad;conditions.append(dict(name=name,tau=t,even=a0,odd=b0,true_count=M,false_negative=bad))
   ds=[]
   for p in primes(len(C),n):
    a,_,_=solve(n,C,p=p);assert a=={k:v%p for k,v in h.items() if v%p};gp=Counter()
    for (e,i),v in a.items():gp[e]=(gp[e]+v)%p
    d=rankdiff(gp,len(C),p);assert d==int(M%p!=0);ds.append(d);modrows.append(dict(name=name,p=p,rank_difference=d,count=M,extra=False))
   assert max(ds)==int(M>0)
   if name=='one_clause':
    d=rankdiff(g,1,7);assert d==0;modrows.append(dict(name=name,p=7,rank_difference=d,count=M,extra=True))
   q=len(C)+1;z=sum(sum(v*np.exp(2j*np.pi*k*e/q) for e,v in g.items()) for k in range(q))/q;maxfourier=max(maxfourier,abs(z-M))
  else:
   if family=='equality':assert M==2
   if family=='cycle':assert M==(0 if name.endswith('True') else 2)
   if family=='star':assert M==2**(n-1)+1
   if family=='chain':
    a,b,c=1,2,4
    for _ in range(3,n+1):a,b,c=b,c,a+b+c
    assert M==c
  base,bs,_=solve(n,C,adaptive=False)
  if base is not None:assert base==h
  for xi in (-1.,-.9,-.1,-.001,0.,.001,.1,.9,1.):
   pr=M/2**n;psi=np.array([math.sqrt(pr),math.sqrt(1-pr)],complex);F=-1j*np.array([[0,1],[xi,0]],complex);D=np.diag([math.sqrt(1-xi*xi),0]);J=np.vstack((F,D));err=float(np.linalg.norm(J.conj().T@J@psi-psi));maxqerr=max(maxqerr,err);assert err<1e-12
   ie=None
   if xi:ie=float(np.linalg.norm((-F/xi)@F@psi-psi));assert ie<1e-12
   quantum.append(dict(name=name,xi=xi,sat_weight=pr,worst_inverse_probability=xi*xi if xi else '',recovery_error=err,inverse_error=ie))
  rows.append(dict(name=name,family=family,n=n,m=len(C),sat_count=M,min_energy=emin,witness_energy=energy(x,C),even_sat=h.get((0,0),0),odd_sat=h.get((0,1),0),width=s['width'],natural_width=bs['width'],natural_limit=bs['limit'],products=s['products'],natural_products=bs['products'],rows=s['rows'],natural_rows=bs['rows'],peak=s['peak'],natural_peak=bs['peak'],record=s['record'],splits=s['splits'],seconds=s['seconds'],natural_seconds=bs['seconds']))
  print(name,n,M,s['width'],bs['width'],flush=True)
 write('cases.csv',rows);write('conditions.csv',conditions);write('quantum.csv',quantum);write('modular.csv',modrows);(P/'inputs.json').write_text(json.dumps(inputs,indent=2))
 summary=dict(cases=len(rows),sat=sum(r['sat_count']>0 for r in rows),unsat=sum(r['sat_count']==0 for r in rows),brute_cases=sum(r['n']<=12 for r in rows),condition_runs=len(conditions),modular_rank_checks=len(modrows),condition_false_negatives=miss,quantum_runs=len(quantum),max_quantum_error=maxqerr,max_fourier_error=float(maxfourier),reversible_splits=sum(r['splits'] for r in rows),natural_limits=sum(r['natural_limit'] for r in rows),total_products=sum(r['products'] for r in rows),total_recovery_coeff=sum(r['record'] for r in rows))
 (P/'results.json').write_text(json.dumps(summary,indent=2));print(summary)
if __name__=='__main__':main()
