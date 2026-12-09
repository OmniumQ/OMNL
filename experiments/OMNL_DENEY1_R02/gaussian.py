import numpy as np
from scipy.integrate import solve_ivp
from pathlib import Path
import json
# Exact invariant product-Gaussian sector of the g=0 infinite-dimensional problem.
def rhs(A,y):
 X,P,C,t=y;H=np.sqrt((.1+np.exp(-3*A)*(X+P))/3);return [3*X+2*C/H,-3*P-2*C/H,(P-X)/H,1/H]
s=solve_ivp(rhs,[0,np.log(2)],[.5,.5,0,0],rtol=2e-12,atol=2e-14,method='DOP853',dense_output=True)
a=np.linspace(0,np.log(2),1001);x,p,c,t=s.sol(a);mu=(x+p-1)/2;r=mu/(1+mu);rmax=float(r.max());out=dict(H_final=float(np.sqrt((.1+(x[-1]+p[-1])/8)/3)),t_final=float(t[-1]),det_error=float(np.max(abs(x*p-c*c-.25))),max_q_sample=rmax,analytic_q_bound=7/9,analytic_joint_tail_prob_bound_N72=float(2*(7/9)**36/np.sqrt(1-7/9)),sample_joint_tail_prob_bound_N72=float(2*rmax**36/np.sqrt(1-rmax)))
Path(__file__).with_name('gaussian.json').write_text(json.dumps(out,indent=2));print(out)
