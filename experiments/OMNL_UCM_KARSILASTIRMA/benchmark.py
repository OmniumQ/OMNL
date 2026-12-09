import numpy as np,csv,json,time
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
import run as om
from r02_model import parts,B,L,edges,T
P=Path(__file__).parent
orig=om.sort_edges
levels=[0,1,1,1,2,2,2]; priorities=[tuple(sorted((levels[u],levels[v]),reverse=True)) for u,v in edges]
def top(t,x,K,k):
 o,c=orig(t,x,K,k);return sorted(o,key=lambda j:priorities[j],reverse=True),c
om.sort_edges=top
def init(eps):
 x=np.tile(np.array([1,1j])/np.sqrt(14),(7,1)).astype(complex);x[1,0]+=eps;x[6,1]-=1j*eps;return x/np.linalg.norm(x)
def rhs(t,v,K,k):
 a,b,_=parts(t,v.reshape(7,2),K,k);return (-1j*(a+b)).ravel()
def classical(K,k,eps,tol):
 start=time.perf_counter();s=solve_ivp(rhs,(0,T),init(eps).ravel(),args=(K,k),method='DOP853',rtol=tol,atol=tol*.01);assert s.success
 return s.y[:,-1].reshape(7,2),s.nfev,time.perf_counter()-start
# Four qubits, two unused states; feedback reads simulated amplitudes, not a physical QPU.
def ham(t,x,K,k):
 q=(abs(x[:,1])**2-abs(x[:,0])**2)/np.maximum(1,np.sum(abs(x)**2,axis=1));r=.65+.1*q;th=7*t+.65*q
 fp={-1:np.cosh,0:lambda r:np.ones_like(r),1:np.cos}[K](r);d=(2*np.pi/T)*(1-fp)/2-.12
 n=.25*abs(x)**2/(1+abs(x)**2);a=(1+.2*q)*np.exp(-1j*th)
 w=1+.25*np.sum(abs(B.T@x)**2,axis=1);H=np.zeros((16,16),complex);H[:14,:14]=np.kron(k*((B*w)@B.T),np.eye(2))
 for j in range(7):H[2*j:2*j+2,2*j:2*j+2]+=np.array([[-d[j]+n[j,0],a[j]],[a[j].conj(),d[j]+n[j,1]]])
 return H
def evolve(H,z,h):
 w,V=eigh(H);return V@(np.exp(-1j*h*w)*(V.conj().T@z))
def quantum(K,k,eps,N):
 start=time.perf_counter();z=np.zeros(16,complex);z[:14]=init(eps).ravel();h=T/N;match=0.;leak=0.;nr=0.
 for j in range(N):
  t=j*h;H=ham(t,z[:14].reshape(7,2),K,k)
  if j==0:match=np.linalg.norm(-1j*H[:14,:14]@z[:14]-rhs(t,z[:14],K,k))
  mid=evolve(H,z,h/2);z=evolve(ham(t+h/2,mid[:14].reshape(7,2),K,k),z,h);nr=max(nr,abs(np.vdot(z,z).real-1));leak=max(leak,np.linalg.norm(z[14:]))
 return z[:14].reshape(7,2),dict(seconds=time.perf_counter()-start,ham_evaluations=2*N,norm_drift=nr,leak=leak,rhs_match=match)
rows=[]
for K in [-1,0,1]:
 for k in [1,10,100,1000]:
  for eps in [0,.05]:
   N=max(40,int(.4*k));ref,rf,rt=classical(K,k,eps,1e-12);c,cf,ct=classical(K,k,eps,1e-9)
   q0,_=quantum(K,k,eps,N);q,qa=quantum(K,k,eps,2*N)
   o0,oa0,_=om.solve(K,k,eps,N,.01);o,oa,_=om.solve(K,k,eps,2*N,.01)
   row=dict(K=K,k=k,eps=eps,N=2*N,classic_error=float(np.linalg.norm(c-ref)),classic_nfev=cf,classic_s=ct,ref_nfev=rf,ref_s=rt,quantum_error=float(np.linalg.norm(q-ref)),quantum_refinement=float(np.linalg.norm(q-q0)),**{'q_'+a:b for a,b in qa.items()},omnl_error=float(np.linalg.norm(o-ref)),omnl_refinement=float(np.linalg.norm(o-o0)),omnl_s=oa['seconds'],omnl_modes=oa['mean_modes'],omnl_rank1_steps=oa['rank1_steps'],omnl_sum_cut=oa['sum_cut'],omnl_norm_balance=oa['norm_balance'],omnl_keys=oa['key_calls'],omnl_switch=oa['mode_switches'])
   rows.append(row);print(K,k,eps,'error',row['classic_error'],row['quantum_error'],row['omnl_error'],flush=True)
   with (P/'results.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
summary={}
for name in ['classic','quantum','omnl']:
 e=np.array([r[name+'_error'] for r in rows]);s=np.array([r[{'classic':'classic_s','quantum':'q_seconds','omnl':'omnl_s'}[name]] for r in rows]);summary[name]=dict(max_error=float(e.max()),median_error=float(np.median(e)),seconds=float(s.sum()),pass_001=int(np.sum(e<=.01)),pass_1e5=int(np.sum(e<=1e-5)))
summary.update(n=len(rows),q_max_norm=max(r['q_norm_drift'] for r in rows),q_max_leak=max(r['q_leak'] for r in rows),q_max_rhs_match=max(r['q_rhs_match'] for r in rows),omnl_max_norm_balance=max(r['omnl_norm_balance'] for r in rows),omnl_max_cut=max(r['omnl_sum_cut'] for r in rows),omnl_max_refinement=max(r['omnl_refinement'] for r in rows),quantum_max_refinement=max(r['quantum_refinement'] for r in rows),mean_modes=float(np.mean([r['omnl_modes'] for r in rows])),omnl_keys=sum(r['omnl_keys'] for r in rows),classic_nfev=sum(r['classic_nfev'] for r in rows),quantum_ham=sum(r['q_ham_evaluations'] for r in rows),omnl_steps=sum(r['N'] for r in rows))
(P/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2),flush=True)
