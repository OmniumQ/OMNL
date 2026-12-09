from scaled import *
# Each parity sector has independent adaptive source size. State evolves through common H.
def integr(g,mixed,N,tol,cap=128):
 n=24;z=ground(n,g,mixed)
 while n<cap and residual(0,z,blocks(n,g,mixed),g)>min(tol*.1,1e-7):n=min(cap,n+16);z=ground(n,g,mixed)
 sizes=[n]*len(z);pairs=[(0,0),(0,1),(1,0),(1,1)] if mixed else [(0,0)];n0=n
 def bs():return [blocks(s,g,True)[2*i+j] for s,(i,j) in zip(sizes,pairs)]
 def leaks(A,z,B,H):
  out=[]
  for v,b in zip(z,B):
   m=v.shape[0];w=np.pad(v,((0,1),(0,1)));i,j=int(b.a.ids[0]),int(b.b.ids[0]);r=op(w,0,g*np.exp(-3*A),i,j)/H;r[m,:m]+=0.75j*np.sqrt((2*m-1+i)*(2*m+i))*v[-1,:];r[:m,m]+=0.75j*np.sqrt((2*m-1+j)*(2*m+j))*v[:,-1];r[:m,:m]=0;out.append(np.linalg.norm(r))
  return np.array(out)
 def source_obs(A,z,B):
  # ONL AR pair of even/odd total parity: energy channels reconstructed by sum and difference.
  k=[];v=[];w=[];mass=[]
  for x,b in zip(z,B):
   a,c=b.a,b.b;k.append(np.vdot(x,a.p@x+x@c.p).real/2);v.append(np.vdot(x,a.x@x+x@c.x).real/2);w.append(g*np.vdot(x,a.x@x@c.x).real/2);mass.append(np.vdot(x,x).real)
  a3=np.exp(3*A);s=np.array([(-1)**(i+j) for i,j in pairs]);vals=np.array([k,v,w,mass]);total=vals.sum(1);diff=vals@s;plus=(total+diff)/2;minus=(total-diff)/2;K,V,W,m=plus+minus
  # QD parity quotient: E[Pi_Q Pi_C^-1]; actual sector probabilities select exact zero blocks
  qd=diff[-1];err=max(np.max(abs(plus-vals[:,s==1].sum(1))),np.max(abs(minus-vals[:,s==-1].sum(1))),abs(plus[-1]**2+minus[-1]**2+2*plus[-1]*minus[-1]-m*m))
  return .1+(K+V+W/a3)/a3,-.1+(K-V-W/a3)/a3,qd,err
 h=np.log(2)/N;B=bs();r0,p,q0,_=source_obs(0,z,B);H0=np.sqrt(r0/3);J=tt=0.;maxleak=integ=cut=norm=cont=arerr=qderr=0.;hits=0;growth=0;sortcalls=sw=0;old=None;meanrank=0.;maxrank=0;coef=0.;w0=np.array([np.vdot(v,v).real for v in z]);sectorerr=0.;tic=time.perf_counter();hist=[]
 for step in range(N):
  A=step*h;r,p,q,e=source_obs(A,z,B);H=np.sqrt(r/3);L=leaks(A,z,B,H)
  # SORT orders the growing sources, AS chooses whether their outside flow exceeds the allocated budget.
  model=Model([Source((float(L[i]),0.,0.),(float(w0[i]),0.,0.),pairs[i],0) for i in range(len(z))],0);order=model.sort()[::-1];sortcalls+=sum(model.calls)
  if old is not None:sw+=sum(a!=b for a,b in zip(old,order))
  old=order
  for i in order:
   while L[i]>tol/np.sqrt(len(z)) and sizes[i]<cap:
    sizes[i]=min(cap,sizes[i]+16);z[i]=extend([z[i]],sizes[i])[0];B=bs();growth+=1;L=leaks(A,z,B,H)
  normL=np.linalg.norm(L);maxleak=max(maxleak,normL);hits+=int(normL>tol);integ+=h*normL
  pred=[None]*len(z)
  for i in order:pred[i]=flow(z[i],A+h/4,h/2,H,B[i],g)
  rm,pm,_,_=source_obs(A+h/2,pred,B);Hm=np.sqrt(rm/3);dt=div(h,Hm,A+h/2);new=[None]*len(z);ranks=[]
  for i in order:
   v=flow(z[i],A+h/2,h,Hm,B[i],g);u,s,vh=svd(v,full_matrices=False,lapack_driver='gesvd');tails=np.r_[np.cumsum(s[::-1]**2)[::-1],0.];rank=max(1,int(np.flatnonzero(tails<=(1e-8/N/len(z))**2)[0]));y=(u[:,:rank]*s[:rank])@vh[:rank];y*=np.linalg.norm(v)/np.linalg.norm(y);cut+=np.linalg.norm(y-v);new[i]=y;ranks.append(rank);coef+=rank*(sizes[i]+1)
  z=new;meanrank+=sum(ranks);maxrank=max(maxrank,sum(ranks));J+=3*h*(rm+pm);tt+=dt;r,p,q,e=source_obs(A+h,z,B);w=np.array([np.vdot(v,v).real for v in z]);norm=max(norm,abs(w.sum()-1));sectorerr=max(sectorerr,max(abs(w-w0)));cont=max(cont,abs(r+J-r0));arerr=max(arerr,e);qderr=max(qderr,abs(q-q0))
  if step%max(1,N//32)==0 or step==N-1:hist.append(dict(step=step+1,sizes=sizes.copy(),rank=sum(ranks),H=float(np.sqrt(r/3)),leak=float(normL)))
 r,p,q,e=source_obs(np.log(2),z,B);L=np.linalg.norm(leaks(np.log(2),z,B,np.sqrt(r/3)));row=dict(g=g,mixed=int(mixed),steps=N,tol=tol,n0=n0,sizes=';'.join(map(str,sizes)),dense_coeff=sum(v.size for v in z),mean_factor_coeff=coef/N,H_final=np.sqrt(r/3),t=tt,max_leak=max(maxleak,L),leak_integral_left=integ,cap_hits=hits,growth=growth,norm_err=norm,sector_err=sectorerr,continuity_err=cont,AR_SR_err=arerr,QD_err=qderr,rank_jump=cut,mean_rank=meanrank/N,max_rank=maxrank,sort_calls=sortcalls,sort_switches=sw,seconds=time.perf_counter()-tic)
 return row,z,hist
if __name__=='__main__':
 rows=[];logs=[]
 for g,mixed in [(0.,False),(.5,False),(2.,False),(.5,True)]:
  prev=None
  for N,tol in [(768,1e-3),(1536,1e-4)]:
   r,z,hist=integr(g,mixed,N,tol);r['state_refine']='';r['H_refine']=''
   if prev:
    a,b=prev;n=2*max(max(v.shape[0] for v in z),max(v.shape[0] for v in b));x,y=extend(z,n),extend(b,n);p=sum(np.vdot(u,v) for u,v in zip(x,y));p/=abs(p);r['state_refine']=float(np.sqrt(sum(np.linalg.norm(p*u-v)**2 for u,v in zip(x,y))));r['H_refine']=abs(a['H_final']-r['H_final'])
   prev=r,z;rows.append(r);logs.append(dict(row=r,history=hist));print(r,flush=True)
   with (P/'integrated.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(r));w.writeheader();w.writerows(rows)
   (P/'integrated_trace.json').write_text(json.dumps(logs,indent=2))
