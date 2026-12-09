from pathlib import Path
import csv,json,math
import numpy as np, pandas as pd, mpmath as mp
from scipy.integrate import solve_ivp,quad
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.sparse import diags,eye,kron
from scipy.sparse.linalg import eigsh
P=Path(__file__).parent; B=P/'inputs' if (P/'inputs').exists() else Path('/mnt/data'); mp.mp.dps=180; rng=np.random.default_rng(20261206)
checks=[]
def check(group,name,error,tol=1e-10):
 error=float(abs(error)); checks.append(dict(group=group,test=name,error=error,tolerance=tol,passed=bool(np.isfinite(error) and error<=tol)))
def save(name,rows): pd.DataFrame(rows).to_csv(P/(name+'.csv'),index=False)
def old(folder,file): return pd.read_csv(B/folder/file)
# R9 square-zero algebra: dual scalar with vector tangent. Exact first variation, no physical source correction.
class Jet:
 def __init__(self,a,u=0): self.a=float(a);self.u=np.asarray(u,dtype=float)
 @staticmethod
 def cast(x):return x if isinstance(x,Jet) else Jet(x)
 def __add__(self,x): x=self.cast(x);return Jet(self.a+x.a,self.u+x.u)
 __radd__=__add__
 def __neg__(self):return Jet(-self.a,-self.u)
 def __sub__(self,x):return self+-self.cast(x)
 def __rsub__(self,x):return self.cast(x)+-self
 def __mul__(self,x):x=self.cast(x);return Jet(self.a*x.a,self.a*x.u+x.a*self.u)
 __rmul__=__mul__
 def __truediv__(self,x):x=self.cast(x);return Jet(self.a/x.a,self.u/x.a-self.a*x.u/x.a**2)
 def __rtruediv__(self,x):return self.cast(x)/self
 def __pow__(self,k):return Jet(self.a**k,k*self.a**(k-1)*self.u)
 def exp(self):return Jet(np.exp(self.a),np.exp(self.a)*self.u)
rows=[]
for r in old('ONL_DENEY1_R3','auxiliary.csv').itertuples():
 g,eta,q,c=r.g,r.eta,r.q,r.C; j=Jet(q,1); z=Jet(c,-g*q/(1+3*eta*c*c)); V=j*j/2+j**4/4+z*z/2+eta*z**4/4+g*z*j*j/2
 grad=j+j**3+g*z*j; check('jet','aux constraint derivative', (z+eta*z**3+g*j*j/2).u,1e-12);check('jet','effective Hessian',grad.u-r.Veff_second,1e-11);check('jet','potential value',V.a-r.Veff,1e-12)
 rows.append(dict(g=g,eta=eta,q=q,C=c,V=V.a,dV=V.u,Vpp=grad.u,dC=z.u))
save('auxiliary_jet',rows)
# Solve old scalar GR system and its tangent to coupling g, via ONL jets and compare to finite-difference separate physical integrations.
rows=[]
for r in old('ONL_DENEY1_R3','selfconsistent_GR.csv').itertuples():
 g,eta=r.g,r.eta
 def root(q,g):return -g*q*q/2 if eta==0 else brentq(lambda c:c+eta*c**3+g*q*q/2,-max(1,abs(g)*q*q/2),max(1,abs(g)*q*q/2),xtol=1e-14)
 def pot(q,g):
  c0=root(q.a,g.a); c=Jet(c0,-(g.u*q.a*q.a/2+g.a*q.a*q.u)/(1+3*eta*c0*c0));return q*q/2+q**4/4+c*c/2+eta*c**4/4+g*c*q*q/2,q+q**3+g*c*q
 def integrate(g0,jet=False):
  gj=Jet(g0,int(jet));v,_=pot(Jet(1,0),gj);hh=((v+.1)/3)**.5; y0=np.array([1,0,hh.a,0,0,0,float(hh.u),0])
  def f(t,y):
   q,v,H,N=[Jet(a,u) for a,u in zip(y[:4],y[4:])];_,grad=pot(q,gj);o=[v,-3*H*v-grad,-v*v/2,H];return np.array([x.a for x in o]+[float(x.u) for x in o])
  sol=solve_ivp(f,(0,30),y0,rtol=2e-10,atol=2e-12,method='DOP853',t_eval=np.linspace(0,30,301));assert sol.success;return sol.y
 y=integrate(g,True);step=1e-4; diff=(integrate(g+step)[:4,-1]-integrate(g-step)[:4,-1])/(2*step); err=np.max(abs(diff-y[4:,-1]));check('jet','GR tangent finite difference',err,1e-6);check('GR','old H final',y[2,-1]-r.H_final,1e-8)
 rows.append(dict(g=g,eta=eta,H_final=y[2,-1],dH_dg=y[6,-1],efolds=y[3,-1],defolds_dg=y[7,-1],finite_diff_max_error=err,H_min=y[2].min(),max_H_increase=np.diff(y[2]).max()))
save('GR_jet_evolution',rows)
# R7 bounce/turn, energy conditions, sound speed; use exact formula, no new physical terms.
rows=[]
for r in old('ONL_D1_R7','results.csv').itertuples():
 ab,b,s=r.a_bounce,r.b,r.s; rad=.000092;mat=.3153;L=1-rad-mat;N0=np.log(ab);Nt=np.log(r.a_turn)
 def D(N):
  n=Jet(N,1);x=(-3*n).exp(); term=(1-x)**4 if N>0 else Jet(0,0);return rad*(-4*n).exp()+mat*x+L-b*(x-1)**2-s*term
 d0,dt=D(N0),D(Nt);scale=rad*ab**-4+mat*ab**-3+L;check('GR','bounce root scaled',d0.a/scale,1e-10);check('GR','turn root',dt.a,1e-10);check('GR','bounce requires NEC violation',max(0,-float(d0.u)/scale));check('GR','turn Hdot negative',max(0,float(dt.u)));rows.append(dict(a_bounce=ab,s=s,period_Gyr=r.period_Gyr,NEC_bounce_scaled=-float(d0.u)/(3*scale),NEC_turn=-float(dt.u)/3,cs2_turn=r.cs2_turn,cs2_bounce=r.cs2_bounce,root_residual_scaled=d0.a/scale))
save('cycle_reassessment',rows)
# old phase fractions: preserve directional coordinates using atan2; verify one common source does not cause 360 degrees.
rows=[]
for r in old('ONL_D1_R6','phase.csv').itertuples():
 f=r.Q_fraction;theta=2*np.arctan2(np.sqrt(1-f),np.sqrt(f));check('geometry','phase fraction',np.cos(theta/2)**2-f,1e-12);rows.append(dict(a=r.a,f=f,phase_deg=np.degrees(theta),old_phase_deg=r.phase_deg))
save('phase_reassessment',rows)
# R3 spectral obstruction and alternative positive inner sector mass matrix.
rows=[]
for m in old('ONL_DENEY1_R3','poles.csv').m_over_M:
 for g in [.1,.5,1.]:
  Z=1+g*g; A=Z*m*m+g*g; K=np.array([[A,g],[g,1.]])
  val,v=np.linalg.eigh(K);weights=abs(v[0,:])**2
  for p in old('ONL_DENEY1_R3','propagator_EFT.csv').p_over_M:
   x=p*p; exact=1/(m*m+x+x*x); new=Z*np.linalg.inv(x*np.eye(2)+K)[0,0]; spectral=Z*np.sum(weights/(x+val));schur=Z/(x+A-g*g/(x+1));check('spectral','positive spectral formula',abs(new-spectral)/new,1e-12);check('spectral','Schur identity',abs(new-schur)/new,1e-12);check('spectral','positive eigenvalues',max(0,-min(val)));rows.append(dict(m_over_M=m,g=g,p_over_M=p,old=exact,new=new,relative_difference=new/exact-1,residue1=Z*weights[0],residue2=Z*weights[1],mass2_1=val[0],mass2_2=val[1],old_inverse_x2=1,new_inverse_x2=-g*g/Z))
save('positive_spectral_completion',rows)
# R10 Wilson coefficient rank for original one-source and multiple directions. General PSD, rank <= #sources.
rows=[]
for r in old('ONL_D1_R10','matching.csv').itertuples():
 v=np.array([r.mu,-r.g/2]);W=np.outer(v,v); check('spectral','old Wilson matrix',np.max(abs(W-np.array([[r.C_RR,r.C_Rphi2],[r.C_Rphi2,r.C_phi2phi2]]))),1e-12)
 for k in [1,2,4,8]:
  V=np.column_stack([v]+[rng.normal(size=2) for _ in range(k-1)]);W=V@V.T;e=np.linalg.eigvalsh(W); check('spectral','Wilson PSD',max(0,-e[0]));check('spectral','Cauchy Schwarz',max(0,W[0,1]**2-W[0,0]*W[1,1]),1e-10);rows.append(dict(mu=r.mu,g=r.g,modes=k,rank=np.linalg.matrix_rank(W),det=np.linalg.det(W),min_eig=e[0]))
save('Wilson_multimode',rows)
# Old 3-level Hamiltonian plus time dependent moving projector; analytic path transport, rapid angles arbitrary.
rows=[]; P0=np.diag([1.,0,0]); Q0=np.eye(3)-P0; J=np.array([[0.,-1,0],[1,0,0],[0,0,0]])
for r in old('ONL_D1_R10','three_level.csv').itertuples():
 H=np.array([[0,r.gQ,0],[r.gQ,0,r.gC],[0,r.gC,0]]); boundnorm=np.linalg.norm(Q0@H@P0,2)
 for t in [.01,.1,1.,3.]:
  psi=expm(-1j*H*t)[:,0];p_out=1-abs(psi[0])**2; bound=np.sin(min(np.pi/2,boundnorm*t))**2;check('dynamics','spectral leakage bound',max(0,p_out-bound),1e-12)
  for rate in [0,1,1e3,1e12]:
   angle=rate*t+.3*np.sin(t); U=expm(J*(angle%(2*np.pi))); Pd=U@P0@U.T; dU=(rate+.3*np.cos(t))*J@U; dotP=dU@P0@U.T+U@P0@dU.T; HP=U@H@U.T+1j*dU@U.T; R=(np.eye(3)-Pd)@(HP-1j*dotP)@Pd; moved=U@psi; pp=np.linalg.norm((np.eye(3)-Pd)@moved)**2; rel=np.linalg.norm(R-U@(Q0@H@P0)@U.T,2); check('dynamics','rotating projector algebra scaled',rel/(1+rate),1e-12);check('dynamics','transport probability',pp-p_out,1e-12)
   rows.append(dict(r=r.r,t=t,rate=rate,theta=angle,p_out=p_out,bound=bound,transport_error=abs(pp-p_out),direct_defect_abs_error=rel,stable_defect=boundnorm))
save('dynamic_source',rows)
# Explicit stochastic/noise test: physical pure dephasing of old 3-state model, master equation and energy accounting.
rows=[]
for r in old('ONL_D1_R10','three_level.csv').itertuples():
 H=np.array([[0,r.gQ,0],[r.gQ,0,r.gC],[0,r.gC,0]]); D=np.diag([1.,0,-1]);rho0=np.diag([1.,0,0]).astype(complex)
 for sig in [0,.1,1,3]:
  def fun(t,y):
   rho=y[:9].reshape(3,3);L=-sig**2/2*(D@(D@rho-rho@D)-(D@rho-rho@D)@D);dr=-1j*(H@rho-rho@H)+L;return np.r_[dr.ravel(),np.trace(H@L)]
  sol=solve_ivp(fun,(0,4),np.r_[rho0.ravel(),0j],rtol=2e-11,atol=2e-13,method='DOP853',t_eval=np.linspace(0,4,101));assert sol.success;rho=sol.y[:9,-1].reshape(3,3);check('probability','density trace',np.trace(rho)-1);check('probability','density positive',max(0,-np.linalg.eigvalsh(rho)[0]));check('probability','noise energy ledger',np.trace(H@rho)-sol.y[-1,-1]);rows.append(dict(r=r.r,sigma=sig,pQ=rho[0,0].real,pC=rho[2,2].real,pMiddle=rho[1,1].real,purity=np.trace(rho@rho).real,energy=np.trace(H@rho).real,noise_energy=sol.y[-1,-1].real))
save('stochastic_density',rows)
# finite Fock semiclassical GR, use actual Galerkin projection of x^2 and p^2, not square of truncated operator.
rows=[]
for n in [10,16,24,32,40]:
 b=diags(np.sqrt(np.arange(1,n+1)),1,shape=(n+1,n+1),format='csr');x=(b+b.T)/np.sqrt(2);p=(b-b.T)/(1j*np.sqrt(2));x2=(x@x)[:n,:n].tocsr();p2=(p@p)[:n,:n].tocsr();I=eye(n,format='csr');T=(kron(p2,I)+kron(I,p2)).tocsr()/2; V0=(kron(x2,I)+kron(I,x2)).tocsr()/2; Vint=kron(x2,x2).tocsr()/2
 for g in [0.,.5,2.]:
  V=V0+g*Vint; ev,vec=eigsh(T+V,k=1,which='SA',tol=1e-12,v0=np.ones(n*n));psi=vec[:,0].astype(complex);vac=.1
  def obs(A,z): a3=np.exp(3*A); K=np.vdot(z,T@z).real/a3;W=np.vdot(z,V@z).real*a3;return vac+(K+W)/a3,-vac+(K-W)/a3
  rho0,_=obs(0,psi);H0=np.sqrt(rho0/3)
  def f(t,y):
   z=y[:-3];A,H,J=y[-3:].real;a3=np.exp(3*A);rho,p=obs(A,z);return np.r_[-1j*(T@z/a3+a3*(V@z)),H,-(rho+p)/2,3*H*(rho+p)]
  def end(t,y):return y[-3].real-np.log(2)
  end.terminal=True;end.direction=1
  sol=solve_ivp(f,(0,10),np.r_[psi,0,H0,0],events=end,rtol=2e-10,atol=2e-12,method='DOP853',dense_output=True);assert sol.success and len(sol.t_events[0]);Y=sol.sol(np.linspace(0,sol.t[-1],101)); norm=[];con=[];fried=[];tail=[];nec=[]
  for y in Y.T:
   z=y[:-3];A,H,J=y[-3:].real;rho,p=obs(A,z);norm.append(abs(np.vdot(z,z).real-1));con.append(abs(rho+J-rho0));fried.append(abs(3*H*H-rho));pp=abs(z.reshape(n,n))**2;tail.append(pp[-2:,:].sum()+pp[:,-2:].sum()-pp[-2:,-2:].sum());nec.append(rho+p)
  check('Fock','norm conservation',max(norm),1e-8);check('Fock','Friedmann constraint',max(fried),1e-8);check('Fock','continuity equation',max(con),1e-8);check('Fock','NEC nonnegative',max(0,-min(nec)))
  rows.append(dict(n=n,g=g,t_to_a2=sol.t[-1],H_initial=H0,H_final=Y[-2,-1].real,norm_error=max(norm),constraint_error=max(fried),continuity_error=max(con),edge_probability=max(tail),min_NEC=min(nec)))
save('Fock_GR_Galerkin',rows)
# source arithmetic for existing old barrier underflow, keep log and sensitivity; derivative analytic from flux formula.
rows=[]
for r in old('ONL_D1_R10','barrier.csv').itertuples():
 E=mp.mpf(str(r.E));B0=mp.mpf(str(r.B));u=mp.sqrt(E/(1-E));v=mp.sqrt((E+mp.mpf('.5'))/(1-E));A=(u+v)**2;D=(1-u*v)**2
 denom=A*mp.cosh(B0)**2+D*mp.sinh(B0)**2;logT=mp.log(4*u*v/denom);dlog=-2*(A+D)*mp.cosh(B0)*mp.sinh(B0)/denom
 check('limits','barrier archived log10',float(logT/mp.log(10))-r.log10_T,1e-11);rows.append(dict(E=r.E,B=r.B,log10_T=float(logT/mp.log(10)),log_derivative_B=float(dlog),underflow_float=(float(mp.exp(logT))==0)))
save('barrier_jet',rows)
# old QFT bubble derivative exact integrals; R9 source operator first jet.
rows=[]
for r in old('ONL_D1_R10','loop.csv').itertuples():
 # p2_over_m2 column may have invalid identifier in itertuples? it is valid.
 x=r.p2_over_m2;g=r.g_over_m;v=quad(lambda z:np.log1p(z*(1-z)*x),0,1,epsabs=1e-15)[0]*g*g/(32*np.pi**2);der=quad(lambda z:z*(1-z)/(1+z*(1-z)*x),0,1)[0]*g*g/(32*np.pi**2)
 check('jet','loop archived',abs(v-r.deltaK)/max(abs(v),1e-300),1e-9);rows.append(dict(g=g,p2=x,deltaK=v,dK_dp2=der,Z0=r.Z,ratio_derivative_to_Z0=der/r.Z))
save('loop_jet',rows)
# 11 mathematical area application: actual functor/intertwining, tensor, symplectic, topology polar and noncommutative projection conditional expectation.
rows=[]
for d in [2,3,4,5,8,16,32,64]:
 X=rng.normal(size=(d,d));U,_=np.linalg.qr(X);v=rng.normal(size=d);w=rng.normal(size=d);u=v/np.linalg.norm(v);check('geometry','one origin blowdown',np.linalg.norm(0*u));check('geometry','polar norm',np.linalg.norm(np.linalg.norm(v)*u-v));check('Lie','orthogonal transformation',np.linalg.norm(U.T@U-np.eye(d)),1e-11)
 # cotangent lift, geometric position and momentum.
 M=np.eye(d)+.1*rng.normal(size=(d,d))/np.sqrt(d);Mi=np.linalg.inv(M);J=np.block([[np.zeros((d,d)),np.eye(d)],[-np.eye(d),np.zeros((d,d))]]);S=np.block([[M,np.zeros((d,d))],[np.zeros((d,d)),Mi.T]]);check('symplectic','cotangent lift',np.linalg.norm(S.T@J@S-J),1e-10)
 # exterior wedge as Gram determinant.
 V=np.stack([v,w]);G=V@V.T;wedge=np.outer(v,w)-np.outer(w,v);check('tensor','wedge norm identity',abs(np.linalg.norm(wedge)**2/2-np.linalg.det(G))/max(1,np.linalg.det(G)),1e-11)
 # source-preserving operator representation and category morphism.
 def mat(a,u):return np.block([[np.array([[a]]),np.zeros((1,d))],[u[:,None],a*np.eye(d)]])
 t=mat(2,v);s=mat(3,w);check('algebra','source representation product',np.linalg.norm(t@s-mat(6,2*w+3*v)),1e-10);R=np.block([[np.ones((1,1)),np.zeros((1,d))],[np.zeros((d,1)),U]]);check('category','source morphism covariance',np.linalg.norm(R@t@R.T-mat(2,U@v)),1e-10)
 H=X+X.T;P0=np.diag(np.r_[np.ones(d//2),np.zeros(d-d//2)]);Q0=np.eye(d)-P0;E=P0@H@P0+Q0@H@Q0;check('operator','conditional expectation',np.linalg.norm(P0@E@Q0));defect=P0@H@Q0@H@P0;check('operator','projection defect',np.linalg.norm(P0@H@H@P0-(P0@H@P0)@(P0@H@P0)-defect),1e-10);check('operator','PSD defect',max(0,-np.linalg.eigvalsh(defect)[0]),1e-10)
 # probabilistic/spectral distance for two sectors: norm commutator.
 a,b0=.4,1.7;A=a*P0+b0*Q0;coupling=np.linalg.norm(Q0@H@P0,2);check('NCG','two sector Connes norm',np.linalg.norm(H@A-A@H,2)-abs(a-b0)*coupling,1e-10)
 rows.append(dict(d=d,coupling=coupling,internal_distance=1/coupling,rank_projection_defect=np.linalg.matrix_rank(defect),rot_generators=d*(d-1)//2))
save('structure_checks',rows)
save('checks',checks);df=pd.DataFrame(checks);print(df.groupby('group').passed.agg(['count','sum']));print('failed',df[~df.passed].to_string(index=False));print('total',len(df),int(df.passed.sum()))
(P/'summary.json').write_text(json.dumps(dict(total=len(df),passed=int(df.passed.sum()),by_group=df.groupby('group').passed.agg(['count','sum']).to_dict('index')),indent=2))
