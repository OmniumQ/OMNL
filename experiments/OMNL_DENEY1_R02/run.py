import numpy as np, csv, json, time
from pathlib import Path
from scipy.linalg import eigh, svd
from scipy.sparse import eye,kron,diags
from scipy.sparse.linalg import eigsh
from functools import lru_cache
P=Path(__file__).parent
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
from onl_sort import Model,Source
@lru_cache(None)
def blocks(n,g,mixed):
 a=[Axis(n,s) for s in range(2)];return [Block(a[i],a[j],g) for i,j in ([(0,0),(0,1),(1,0),(1,1)] if mixed else [(0,0)])]
@lru_cache(None)
def sa(n,s):
 m=np.arange(s,n,2);d=m+.5;o=np.sqrt((m[:-1]+1)*(m[:-1]+2))/2
 return diags([o,d,o],[-1,0,1],format='csr'),diags([-o,d,-o],[-1,0,1],format='csr')
def op(v,A,g,i,j):
 a,p=sa(2*v.shape[0],i);b,q=sa(2*v.shape[1],j);u=a@v
 return (np.exp(-3*A)*(p@v+(q@v.T).T)+np.exp(3*A)*(u+(b@v.T).T+g*(b@u.T).T))/2

def extend(z,n):return [np.pad(v,((0,n//2-v.shape[0]),(0,n//2-v.shape[1]))) for v in z]
def obs(A,z,bs):
 # parity character algebra R[E]/(E²-1), sum/difference readout
 w=np.array([np.vdot(v,v).real for v in z]);kv=np.array([b.energies(v) for b,v in zip(bs,z)]);s=np.array([(-1)**(b.a.ids[0]+b.b.ids[0]) for b in bs]);K,V=kv.sum(0);q=float(s@w);m=w.sum();a,b=(m+q)/2,(m-q)/2
 # AR multiplication and SR recovery; QD parity product with inverse Pi_C=Pi_C
 err=max(abs(a-w[s==1].sum()),abs(b-w[s==-1].sum()),abs(a*a+b*b+2*a*b-m*m),abs(a*a+b*b-2*a*b-q*q))
 return .1+np.exp(-6*A)*K+V,-.1+np.exp(-6*A)*K-V,q,err

def leak(A,z,g,bs):
 H=np.sqrt(obs(A,z,bs)[0]/3);ls=[];en=0.
 for v,b in zip(z,bs):
  m=v.shape[0];i,j=int(b.a.ids[0]),int(b.b.ids[0]);r=op(np.pad(v,((0,1),(0,1))),A,g,i,j)/H;r[:m,:m]=0;ls.append(np.linalg.norm(r));en+=np.vdot(r,op(r,A,g,i,j)).real
 return np.linalg.norm(ls),np.sqrt(max(0,en)),ls

def ground(n,g,mixed):
 v=blocks(n,g,mixed)[0].ground();v*=np.exp(-1j*np.angle(v[0,0]));z=[v]
 if mixed:
  z[0]*=np.sqrt(.97)
  for j in range(1,4):
   v=np.zeros_like(z[0]);v[0,0]=.1*np.exp(.3j*j);z.append(v)
 return z

def div(a,b,c):return ((a-c)+c)/((b-c)+c)-c+c # ONL-MT chart; transport back

def solve(g,mixed,steps,tol,cap=128):
 n=24;z=ground(n,g,mixed)
 while n<cap:
  v=z[0];m=v.shape[0];r=op(np.pad(v,((0,1),(0,1))),0,g,0,0);r[:m,:m]=0
  if np.linalg.norm(r)<min(tol*.05,1e-7):break
  n=min(n+16,cap);z=ground(n,g,mixed)
 n0=n;bs=blocks(n,g,mixed);h=np.log(2)/steps;r0,p,q0,_=obs(0,z,bs);H0=np.sqrt(r0/3);hr=H0;J=tt=0.;sums=np.zeros(4);mx=np.zeros(6);w0=np.array([np.vdot(v,v).real for v in z]);growth=[];hist=[];ranks=[];calls=np.zeros(6,int);sw=0;old=None;cap_hits=0;tic=time.perf_counter()
 for k in range(steps):
  A=k*h;L,LE,ls=leak(A,z,g,bs)
  while L>tol and n<cap:
   n=min(n+16,cap);z=extend(z,n);bs=blocks(n,g,mixed);growth.append((k,n,float(L)));L,LE,ls=leak(A,z,g,bs)
  cap_hits+=int(L>tol);sums[:2]+=h*np.array([L,LE]);mx[0]=max(mx[0],L)
  model=Model([Source((float(ls[i]),0.,0.),(sum(b.energies(v)),0.,0.),(int(b.a.ids[0]),int(b.b.ids[0])),0) for i,(b,v) in enumerate(zip(bs,z))],0);order=model.sort()[::-1];calls+=model.calls
  if old is not None:sw+=sum(a!=b for a,b in zip(order,old))
  old=order;r,p,q,e=obs(A,z,bs);H=np.sqrt(r/3);pred=[None]*len(z)
  for i in order:pred[i]=bs[i].flow(z[i],A+h/4,div(h/2,H,A))
  rm,pm,_,_=obs(A+h/2,pred,bs);Hm=np.sqrt(rm/3);dt=div(h,Hm,A+h/2);new=[None]*len(z);rs=[]
  for i in order:
   v=bs[i].flow(z[i],A+h/2,dt);u,s,vh=svd(v,full_matrices=False,lapack_driver='gesvd');tail=np.r_[np.cumsum(s[::-1]**2)[::-1],0];rank=max(1,int(np.flatnonzero(tail<=(1e-8/steps/len(z))**2)[0]));y=(u[:,:rank]*s[:rank])@vh[:rank];y*=np.linalg.norm(v)/np.linalg.norm(y);d=y-v;K,V=bs[i].energies(d);sums[2]+=np.linalg.norm(d);sums[3]+=np.sqrt(max(0,np.exp(-3*(A+h))*K+np.exp(3*(A+h))*V));new[i]=y;rs.append(rank)
  z=new;ranks.append(sum(rs));tt+=dt;hr-=div(h*(rm+pm),2*Hm,A);J+=3*h*(rm+pm);r,p,q,e=obs(A+h,z,bs);w=np.array([np.vdot(v,v).real for v in z]);mx[1:]=np.maximum(mx[1:],[abs(w.sum()-1),max(abs(w-w0)),abs(r+J-r0),abs(3*hr**2-r),max(e,abs(q-q0))]);
  if k%max(1,steps//32)==0 or k==steps-1:hist.append(dict(step=k+1,n=n,H=float(np.sqrt(r/3)),rank=sum(rs),leak=float(L)))
 L,LE,_=leak(np.log(2),z,g,bs);r=obs(np.log(2),z,bs)[0];row=dict(g=g,mixed=int(mixed),steps=steps,tol=tol,n0=n0,n=n,growth=len(growth),cap_hits=cap_hits,H0=H0,H_final=np.sqrt(r/3),t=tt,max_leak=max(mx[0],L),leak_integral_left=sums[0],energy_leak_integral_left=sums[1],rank_jump=sums[2],energy_rank_jump=sums[3],mean_rank=np.mean(ranks),max_rank=max(ranks),dense_coeff=sum(v.size for v in z),norm_err=mx[1],sector_err=mx[2],cont_err=mx[3],ray_err=mx[4],AR_SR_QD_err=mx[5],sort_calls=int(calls.sum()),sort_switches=sw,seconds=time.perf_counter()-tic)
 return row,z,hist,growth
if __name__=='__main__':
 rows=[];details=[]
 for g,mixed in [(0.,False),(.5,False),(2.,False),(.5,True)]:
  prev=None
  for steps,tol in [(384,1e-2),(768,1e-3),(1536,1e-4)]:
   r,z,hist,growth=solve(g,mixed,steps,tol)
   r['state_refine']='';r['H_refine']=''
   if prev:
    r0,z0=prev;n=max(r['n'],r0['n']);a=extend(z,n);b=extend(z0,n);p=sum(np.vdot(x,y) for x,y in zip(a,b));p=p/abs(p);r['state_refine']=float(np.sqrt(sum(np.linalg.norm(x*p-y)**2 for x,y in zip(a,b))));r['H_refine']=abs(r['H_final']-r0['H_final'])
   prev=(r,z);rows.append(r);details.append(dict(row=r,history=hist,growth=growth));print(r,flush=True)
   with (P/'results.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
   (P/'trace.json').write_text(json.dumps(details,indent=2))
