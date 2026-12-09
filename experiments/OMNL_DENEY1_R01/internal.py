import csv,zipfile,numpy as np
from pathlib import Path
P=Path(__file__).parent
with zipfile.ZipFile('/mnt/data/ONL_GITHUB_RESEARCH_2026-12-08_COMPLETE_TR_EN.zip') as z:
 (P/'source_three_level.csv').write_bytes(z.read('experiments/01_GR_QFT/archive/D1-10/ONL_D1_R10/three_level.csv'))
R=np.array([[1,0,1],[0,np.sqrt(2),0],[-1,0,1]])/np.sqrt(2)
rows=[]
for a in csv.DictReader((P/'source_three_level.csv').open()):
 q,c=float(a['gQ']),float(a['gC']);H=np.array([[0,q,0],[q,0,c],[0,c,0]]);G=R@H@R.T;w=np.hypot(q,c);u=R@np.array([1,0,0]);err=norm=0;pc=0
 for t in np.linspace(0,2*np.pi/w,401):
  v=u-1j*np.sin(w*t)/w*(G@u)+(np.cos(w*t)-1)/w**2*(G@G@u);x=R.T@v;norm=max(norm,abs(np.vdot(x,x).real-1));err=max(err,np.linalg.norm(R@x-v));pc=max(pc,abs(x[2])**2)
 rows.append(dict(r=a['r'],max_transfer=pc,archive_error=abs(pc-float(a['PC_transfer_max'])),norm_error=norm,reconstruction_error=err,symmetric_coupling=G[0,1],antisymmetric_coupling=G[2,1]))
with (P/'internal.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(rows)
