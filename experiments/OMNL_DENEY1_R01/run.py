import numpy as np, csv, time, zipfile
from pathlib import Path
from scipy.linalg import eigh
from scipy.sparse import eye,kron
from scipy.sparse.linalg import eigsh
P=Path(__file__).parent
base='experiments/01_GR_QFT/archive/D1-F/ONL_D1_YENI/'
with zipfile.ZipFile('/mnt/data/ONL_GITHUB_RESEARCH_2026-12-08_COMPLETE_TR_EN.zip') as z:
 for f in ['README.md','Fock_GR_Galerkin.csv','run.py']:(P/('source_'+f)).write_bytes(z.read(base+f))
old={(int(r['n']),float(r['g'])):r for r in csv.DictReader((P/'source_Fock_GR_Galerkin.csv').open())}
class Axis:
 def __init__(self,n,s):
  self.ids=np.arange(s,n,2);m=self.ids;d=m+.5;off=np.sqrt((m[:-1]+1)*(m[:-1]+2))/2
  self.x=np.diag(d)+np.diag(off,1)+np.diag(off,-1);self.p=np.diag(d)-np.diag(off,1)-np.diag(off,-1)
  self.xv,self.xu=eigh(self.x);self.pv,self.pu=eigh(self.p)
class Block:
 def __init__(self,a,b,g):
  self.a=a;self.b=b;self.g=g;self.tv=(a.pv[:,None]+b.pv[None,:])/2;self.vv=(a.xv[:,None]+b.xv[None,:]+g*a.xv[:,None]*b.xv[None,:])/2
 def energies(self,z):
  a,b=self.a,self.b;return np.vdot(z,a.p@z+z@b.p).real/2,np.vdot(z,a.x@z+z@b.x+self.g*a.x@z@b.x).real/2
 def flow(self,z,A,dt):
  a,b=self.a,self.b;a3=np.exp(3*A)
  def kick(z,u,v,ev,h):return u@((u.T@z@v)*np.exp(-1j*h*ev))@v.T
  z=kick(z,a.pu,b.pu,self.tv,dt/(2*a3));z=kick(z,a.xu,b.xu,self.vv,dt*a3);return kick(z,a.pu,b.pu,self.tv,dt/(2*a3))
 def ground(self):
  a,b=self.a,self.b;m=len(a.ids);n=len(b.ids);I=eye(m);J=eye(n);H=(kron(a.p+a.x,J)+kron(I,b.p+b.x)+self.g*kron(a.x,b.x))/2
  ev,v=eigsh(H.tocsr(),k=1,which='SA',tol=1e-13,v0=np.ones(m*n));return v[:,0].reshape(m,n).astype(complex)
def solve(n,g,N,mixed=False):
 axes=[Axis(n,s) for s in range(2)];pairs=[(0,0),(0,1),(1,0),(1,1)] if mixed else [(0,0)];blocks=[Block(axes[i],axes[j],g) for i,j in pairs];z=[blocks[0].ground()]
 if mixed:
  z[0]*=np.sqrt(.97)
  for j in range(1,4):
   v=np.zeros_like(z[0]);v[0,0]=.1*np.exp(.3j*j);z.append(v)
 def obs(A,z):
  K,W=np.sum([b.energies(v) for b,v in zip(blocks,z)],axis=0);a3=np.exp(3*A);return .1+K/a3**2+W,-.1+K/a3**2-W
 def flow(A,z,dt):return [b.flow(v,A,dt) for b,v in zip(blocks,z)]
 h=np.log(2)/N;rho0,_=obs(0,z);H0=np.sqrt(rho0/3);t=0.;Hray=H0;J=0.;normerr=rayerr=conterr=edge=parerr=0.;minnec=1e10;w0=np.array([np.vdot(v,v).real for v in z]);tic=time.perf_counter()
 for k in range(N):
  A=k*h;rho,p=obs(A,z);H=np.sqrt(rho/3);pred=flow(A+h/4,z,h/(2*H));rm,pm=obs(A+h/2,pred);Hm=np.sqrt(rm/3)
  z=flow(A+h/2,z,h/Hm);t+=h/Hm;Hray-=h*(rm+pm)/(2*Hm);J+=3*h*(rm+pm)
  r,p=obs(A+h,z);w=np.array([np.vdot(v,v).real for v in z]);normerr=max(normerr,abs(sum(w)-1));parerr=max(parerr,max(abs(w-w0)));rayerr=max(rayerr,abs(3*Hray**2-r));conterr=max(conterr,abs(r+J-rho0));minnec=min(minnec,r+p)
  ed=sum((abs(v)**2)[(b.a.ids[:,None]>=n-2)|(b.b.ids[None,:]>=n-2)].sum() for b,v in zip(blocks,z));edge=max(edge,ed)
 full=np.zeros((n,n),complex)
 for b,v in zip(blocks,z):full[np.ix_(b.a.ids,b.b.ids)]=v
 sig=np.linalg.svd(full,compute_uv=False);r,p=obs(np.log(2),z)
 return dict(n=n,g=g,mixed=int(mixed),steps=N,active_sectors=len(blocks),active_coeff=sum(v.size for v in z),t_to_a2=t,H_initial=H0,H_final=np.sqrt(r/3),norm_error=normerr,parity_error=parerr,ray_constraint_error=rayerr,continuity_error=conterr,edge_probability=edge,min_NEC=minnec,rank_1e8=int(np.sum(sig>1e-8)),rank1_error=np.sqrt(np.sum(sig[1:]**2)),elapsed=time.perf_counter()-tic)
def save(name,rows):
 with (P/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
 rows=[]
 for n,g,mixed in [(n,g,False) for n in [16,24,40] for g in [0.,.5,2.]]+[(24,g,True) for g in [0.,.5,2.]]:
  for N in [512,1024]:
   r=solve(n,g,N,mixed);rows.append(r);print(n,g,mixed,N,r['H_final'],r['ray_constraint_error'],flush=True)
 save('results.csv',rows);comparisons=[]
 for r in rows:
  if r['steps']!=1024:continue
  c=next(s for s in rows if all(s[k]==r[k] for k in ['n','g','mixed']) and s['steps']==512);a=old.get((r['n'],r['g'])) if not r['mixed'] else None
  comparisons.append(dict(n=r['n'],g=r['g'],mixed=r['mixed'],active_coeff=r['active_coeff'],H_final=r['H_final'],refine_H=abs(r['H_final']-c['H_final']),refine_t=abs(r['t_to_a2']-c['t_to_a2']),archive_H_error=abs(r['H_final']-float(a['H_final'])) if a else '',archive_t_error=abs(r['t_to_a2']-float(a['t_to_a2'])) if a else '',edge_probability=r['edge_probability'],rank1_error=r['rank1_error']))
 save('comparison.csv',comparisons);print('MAX', {k:max(r[k] for r in rows) for k in ['norm_error','parity_error','ray_constraint_error','continuity_error','edge_probability']})
