"""Generate candidates only. Exact checks in bounds.py."""
from explore import solve,Y,P,np
from pathlib import Path
def fit(R,ga,B):
 a=np.r_[np.arange(0,300)/1000,np.arange(60,1000)/200,np.arange(500,5000)/100,np.arange(1000,20*B+1)/20]
 c=None
 for k in range(13):
  c,s,D,it=solve(R,a,ga,c)
  add=[]
  for i in range(2):
   nodes=(a+D[i]-Y[i,0])/R
   nodes=nodes[(nodes>=0)&(nodes<=B)]
   pts=np.unique(np.r_[nodes,a,(nodes[1:]+nodes[:-1])*.5,(a[1:]+a[:-1])*.5])
   cc=np.interp(pts,a,c[i])
   ss=R*pts+Y[i,0]-cc
   err=np.maximum(-ss,cc-(.96*R*(P[i]@np.array([np.interp(ss,a,row) for row in c])**(-ga)))**(-1/ga))
   tol=2e-8
   ins=pts[np.abs(err)>tol]
   add+=list(ins)+list(ss[np.abs(err)>tol])
  if not add: break
  na=np.unique(np.r_[a,np.round(add,9)])
  na=na[(na>=0)&(na<=B)]
  na=na[np.r_[True,np.diff(na)>1e-9]]
  c=np.array([np.interp(na,a,row) for row in c])
  a=na
 return a,c
def finish(ga,r,B):
 R=r/1e5
 a,c=fit(R,ga,B)
 upper=1.0e-6; lower=5e-8
 j=np.interp(0,R*a+.8-(1+upper)*c[0],a)
 x=np.unique(np.r_[np.rint(a*1e9).astype(np.int64),int(1e9*j)])
 c=np.array([np.interp(x/1e9,a,ci) for ci in c])
 m=r*x+np.array([[8],[12]],np.int64)*10**13
 lo=np.minimum(m,np.rint(c*(1-lower)*1e14).astype(np.int64))
 hi=np.minimum(m,np.rint(c*(1+upper)*1e14).astype(np.int64))
 for h in [lo,hi]:
  for i in range(2):
   v=m[i]-h[i]
   v=np.maximum.accumulate(v)
   for j in range(1,len(x)):v[j]=min(v[j],v[j-1]+(99990 if (ga,r)==(3,103902) else 99900)*(x[j]-x[j-1]))
   h[i]=m[i]-v
 print('return x 100000',r,'nodes',len(x),'width',np.max(hi-lo)/1e14)
 with open('R%d_%d.txt'%(ga,r),'w') as f:
  for row in np.vstack([x*100000,lo,hi]).T:
   print(*row,file=f)
if __name__=='__main__':
 import sys
 ga,B,*rates=map(int,sys.argv[1:])
 for rate in rates:finish(ga,rate,B)
