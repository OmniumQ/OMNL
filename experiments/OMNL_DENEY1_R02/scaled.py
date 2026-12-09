from run import *
@lru_cache(None)
def db(n,s):
 m=np.arange(s,n,2);off=.5*np.sqrt((m[:-1]+1)*(m[:-1]+2));D=1j*(np.diag(off,-1)-np.diag(off,1));return eigh(D)
def eobs(A,z,bs,g):
 K=V=W=0.
 for v,b in zip(z,bs):
  a,c=b.a,b.b;K+=np.vdot(v,a.p@v+v@c.p).real/2;V+=np.vdot(v,a.x@v+v@c.x).real/2;W+=g*np.vdot(v,a.x@v@c.x).real/2
 a3=np.exp(3*A);return .1+(K+V+W/a3)/a3,-.1+(K-V-W/a3)/a3

def flow(v,A,h,H,b,g):
 a,c=b.a,b.b;i,j=int(a.ids[0]),int(c.ids[0]);n=2*len(a.ids);d,U=db(n,i);e,V=db(n,j)
 def dil(v,h):return U@((U.conj().T@v@V.conj())*np.exp(-1.5j*h*(d[:,None]+e[None,:])))@V.T
 def kick(v,u,w,ev,t):return u@((u.T@v@w)*np.exp(-1j*t*ev))@w.T
 v=dil(v,h/2);v=kick(v,a.pu,c.pu,b.tv,h/(2*H));v=kick(v,a.xu,c.xu,(a.xv[:,None]+c.xv[None,:]+g*np.exp(-3*A)*a.xv[:,None]*c.xv[None,:])/2,h/H);v=kick(v,a.pu,c.pu,b.tv,h/(2*H));return dil(v,h/2)
def residual(A,z,bs,g):
 H=np.sqrt(eobs(A,z,bs,g)[0]/3);rr=0.
 for v,b in zip(z,bs):
  m=v.shape[0];w=np.pad(v,((0,1),(0,1)));i,j=int(b.a.ids[0]),int(b.b.ids[0]);r=op(w,0,g*np.exp(-3*A),i,j)/H
  # exterior D only, sparse creation edge
  r[m,:m]+=1.5j*.5*np.sqrt((2*m-1+i)*(2*m+i))*v[-1,:];r[:m,m]+=1.5j*.5*np.sqrt((2*m-1+j)*(2*m+j))*v[:,-1];r[:m,:m]=0;rr+=np.linalg.norm(r)**2
 return np.sqrt(rr)
def solve2(g,mixed,N,tol,cap=128):
 n=24;z=ground(n,g,mixed)
 while n<cap and residual(0,z,blocks(n,g,mixed),g)>min(tol*.1,1e-6):n=min(cap,n+16);z=ground(n,g,mixed)
 n0=n;h=np.log(2)/N;bs=blocks(n,g,mixed);r0,p=eobs(0,z,bs,g);H0=np.sqrt(r0/3);J=tt=0.;mx=0.;cont=0.;norm=0.;hits=0;integ=0.;tic=time.perf_counter()
 for k in range(N):
  A=k*h;L=residual(A,z,bs,g)
  while L>tol and n<cap:n=min(cap,n+16);z=extend(z,n);bs=blocks(n,g,mixed);L=residual(A,z,bs,g)
  mx=max(mx,L);hits+=int(L>tol);integ+=h*L;r,p=eobs(A,z,bs,g);H=np.sqrt(r/3);pred=[flow(v,A+h/4,h/2,H,b,g) for v,b in zip(z,bs)];rm,pm=eobs(A+h/2,pred,bs,g);Hm=np.sqrt(rm/3);z=[flow(v,A+h/2,h,Hm,b,g) for v,b in zip(z,bs)];J+=3*h*(rm+pm);tt+=h/Hm;r,p=eobs(A+h,z,bs,g);cont=max(cont,abs(r+J-r0));norm=max(norm,abs(sum(np.vdot(v,v).real for v in z)-1))
 L=residual(np.log(2),z,bs,g);r,p=eobs(np.log(2),z,bs,g)
 return dict(g=g,mixed=int(mixed),steps=N,tol=tol,n0=n0,n=n,H_final=np.sqrt(r/3),t=tt,max_leak=max(mx,L),leak_integral_left=integ,cap_hits=hits,norm_err=norm,continuity_err=cont,seconds=time.perf_counter()-tic),z
if __name__=='__main__':
 rows=[]
 for g,mixed in [(0.,False),(.5,False),(2.,False),(.5,True)]:
  prev=None
  for N,tol in [(768,1e-3),(1536,1e-4)]:
   r,z=solve2(g,mixed,N,tol);r['state_refine']='';r['H_refine']=''
   if prev:
    a,b=prev;n=max(a['n'],r['n']);x,y=extend(z,n),extend(b,n);p=sum(np.vdot(u,v) for u,v in zip(x,y));p/=abs(p);r['state_refine']=float(np.sqrt(sum(np.linalg.norm(p*u-v)**2 for u,v in zip(x,y))));r['H_refine']=abs(a['H_final']-r['H_final'])
   prev=r,z;rows.append(r);print(r,flush=True)
   with (P/'scaled.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(r));w.writeheader();w.writerows(rows)
