import os
os.environ.update(OPENBLAS_NUM_THREADS='1')
import numpy as np
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import spsolve
from scipy.optimize import brentq
Y=np.array([[.8],[1.2]])
P=np.array([[.9,.1],[.1,.9]])
def solve(R,a,gamma,c0=None):
 t=.96*R
 g=t**(1/gamma)
 m=R*a+Y
 c=.8+(R-g)*a+np.array([[0],[.02]]) if c0 is None else c0
 for it in range(2200):
  D=(P@c**(-gamma)*t)**(-1/gamma)
  cn=np.array([np.interp(M,A,Z) for M,A,Z in zip(m,np.c_[np.zeros(2),a+D],np.c_[np.zeros(2),D])])
  if np.max(abs(cn-c))<1e-12: break
  c=cn
 return c,m-c,D,it
def mean(R,gamma,report=False):
 a=np.r_[np.arange(0,80)/1000,np.arange(16,400)/200,np.arange(100,1800)/50,np.arange(360,2001)/10]
 c,s,D,it=solve(R,a,gamma)
 n=len(a)
 rows=[];cols=[];vals=[]
 for i in range(2):
  z=s[i].clip(0,a[-1])
  j=np.clip(a.searchsorted(z)-1,0,n-2)
  d=(z-a[j])/(a[j+1]-a[j])
  for h in range(2):
   for k in range(2):
    rows.extend(i*n+np.arange(n));cols.extend(h*n+j+k)
    vals.extend((.9 if i==h else .1)*(d if k else 1-d))
 M=coo_matrix((vals,(rows,cols)),shape=(2*n,2*n)).tocsr()
 B=(eye(2*n)-M).tolil()
 B[:,0]=1
 z=np.zeros(2*n);z[0]=1
 p=spsolve(B.T.tocsc(),z).reshape(2,n)
 S=.5625/(R-.92)
 E=lambda v:np.sum(p*v)
 b=a/S
 if report:
  np.savez(f'art{gamma}.npz',a=a,c=c,s=s,p=p,R=R)
  print('gamma',gamma,'R',R,'S',S,'sup',np.interp(0,a-s[1],a),'c0',c[:,0], 'm1/2/3',E(c**3),E(c**3*b**2),E(c**3*(b-Y)**2),'E[a]',E(a),flush=True)
  print('tail',[(i,E(a>=i)) for i in range(25,70,5)],flush=True)
 return E(a)-S
if __name__=='__main__':
 for ga in [2,3,4,5]:
  r=brentq(lambda r:mean(r,ga),1.015,1.0416,xtol=1e-8)
  mean(r,ga,True)
