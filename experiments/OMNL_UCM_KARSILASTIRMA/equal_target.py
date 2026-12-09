# Load only definitions from benchmark, not its original experiment loop.
from pathlib import Path
exec(Path('benchmark.py').read_text().split('rows=[]')[0])
import pandas as pd
rows=[]
for r in pd.read_csv('results.csv').to_dict('records'):
 K=int(r['K']);k=int(r['k']);eps=r['eps'];N=int(r['N']);row=dict(K=K,k=k,eps=eps,N=N,quantum_error=r['quantum_error'],quantum_seconds=r['q_seconds'],quantum_ham=r['q_ham_evaluations'])
 ref,_,_=classical(K,k,eps,1e-12)
 while row['quantum_error']>1e-5:
  N*=2;z,qa=quantum(K,k,eps,N);row.update(N=N,quantum_error=float(np.linalg.norm(z-ref)),quantum_seconds=row['quantum_seconds']+qa['seconds'],quantum_ham=row['quantum_ham']+qa['ham_evaluations'])
 if eps==0:
  # Diagonal invariant subspace: x_i = y/sqrt(7); exact same local dynamics, B^T x = 0.
  def reduced(t,y):
   x=y/np.sqrt(7);q=abs(x[1])**2-abs(x[0])**2;rr=.65+.1*q;th=7*t+.65*q
   fp={-1:np.cosh,0:lambda r:1.,1:np.cos}[K](rr);d=np.pi/T*(1-fp)-.12;a=(1+.2*q)*np.exp(-1j*th);n=.25*abs(x)**2/(1+abs(x)**2)
   return -1j*np.array([(-d+n[0])*y[0]+a*y[1],a.conjugate()*y[0]+(d+n[1])*y[1]])
  t0=time.perf_counter();s=solve_ivp(reduced,[0,T],np.array([1,1j])/np.sqrt(2),method='DOP853',rtol=1e-9,atol=1e-11);rt=time.perf_counter()-t0
  z=np.tile(s.y[:,-1]/np.sqrt(7),(7,1));row.update(reduced_error=float(np.linalg.norm(z-ref)),reduced_nfev=s.nfev,reduced_seconds=rt,full_seconds=r['classic_s'],full_nfev=r['classic_nfev'])
 rows.append(row)
df=pd.DataFrame(rows);df.to_csv('equal_target.csv',index=False);sym=df[df.eps==0];print('quantum max error',df.quantum_error.max(),'pass',sum(df.quantum_error<=1e-5),'additional ham',df.quantum_ham.sum(),'elapsed incl first fine',df.quantum_seconds.sum(),'max N',df.N.max());print('reduced max error',sym.reduced_error.max(),'nfev',sym.reduced_nfev.sum(),'full nfev',sym.full_nfev.sum(),'reduced seconds',sym.reduced_seconds.sum(),'full seconds',sym.full_seconds.sum());print(sym[['K','k','reduced_error','reduced_nfev','full_nfev']].to_string(index=False))
