"""Optional exploratory NumPy generator for the two candidate enclosures.
Run in an empty directory. Rerun household.py there to validate outputs.
The generator uses floating point. Reproduction across platforms can vary.
The verifier processes all input decimals exactly, independently of generation.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
Y=np.array([[.8],[1.2]])
P=np.array([[.9,.1],[.1,.9]])
def solve2(R,a,c0=None):
 t=.96*R
 m=R*a+Y
 c=.8+.04*R*a+np.array([[0],[.02]]) if c0 is None else c0
 for it in range(3500):
  D=1/(P@(1/c))/t
  cn=np.array([np.interp(M,A,Z) for M,A,Z in zip(m,np.c_[np.zeros(2),a+D],np.c_[np.zeros(2),D])])
  if np.max(abs(cn-c))<1e-13: break
  c=cn
 return c,m-c,D,it
def fit(R):
 a=np.r_[np.arange(0,300)/1000,np.arange(60,1000)/200,np.arange(500,5000)/100,np.arange(1000,8001)/20]
 c=None
 for k in range(10):
  c,s,D,it=solve2(R,a,c)
  add=[]
  for i in range(2):
   nodes=(a+D[i]-Y[i,0])/R
   nodes=nodes[(nodes>=0)&(nodes<=400)]
   pts=np.unique(np.r_[nodes,a,(nodes[1:]+nodes[:-1])*.5,(a[1:]+a[:-1])*.5])
   cc=np.interp(pts,a,c[i])
   ss=R*pts+Y[i,0]-cc
   err=np.maximum(-ss,cc-1/(P[i]@(1/np.array([np.interp(ss,a,row) for row in c])))/(.96*R))
   tol=1e-8
   # all endogenous-grid nodes with nontrivial interpolation error
   ins=pts[np.abs(err)>tol]
   add+=list(ins)+list(ss[np.abs(err)>tol])

  if not add: break
  na=np.unique(np.r_[a,np.round(add,9)])
  na=na[np.r_[True,np.diff(na)>1e-9]]
  c=np.array([np.interp(na,a,row) for row in c])
  a=na
 return a,c
def finish(r):
 R=r/1e5
 a,c=fit(R)
 upper=4.6e-7; lower=1e-8
 j=np.interp(0,R*a+.8-(1+upper)*c[0],a)
 x=np.unique(np.r_[np.rint(a*1e9).astype(np.int64),int(1e9*j)])
 c=np.array([np.interp(x/1e9,a,ci) for ci in c])
 m=r*x+np.array([[8],[12]],np.int64)*10**13
 lo=np.minimum(m,np.rint(c*(1-lower)*1e14).astype(np.int64))
 hi=np.minimum(m,np.rint(c*(1+upper)*1e14).astype(np.int64))
 # enforce slope saving bounds in integer units
 for h in [lo,hi]:
  for i in range(2):
   v=m[i]-h[i]
   v=np.maximum.accumulate(v)
   for j in range(1,len(x)):v[j]=min(v[j],v[j-1]+99900*(x[j]-x[j-1]))
   h[i]=m[i]-v
 print('return x 100000',r,'nodes',len(x),'width',np.max(hi-lo)/1e14)
 def form(k): return '%d.%014d'%divmod(k,10**14)
 with open('R%d.txt'%r,'x') as f:
  for row in np.vstack([x*100000,lo,hi]).T:
   print(' '.join(map(form,row)),file=f)
if __name__=='__main__':
 for r in [104044,104049]:finish(r)
