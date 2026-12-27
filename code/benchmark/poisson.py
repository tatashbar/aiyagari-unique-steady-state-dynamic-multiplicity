"""Rigorous continuous-asset comparisons. --generate needs scipy for discovery only."""
from bounds import *
import sys
def solve(A,T,f):
 import numpy as np
 from scipy.sparse import coo_matrix,eye
 from scipy.sparse.linalg import spsolve
 a=np.asarray(A,dtype=float)/Q;n=len(A)
 rows=[];cols=[];vals=[]
 for i in range(2):
  z=np.array(T[i],float)/Q
  j=np.clip(a.searchsorted(z)-1,0,n-2)
  d=(z-a[j])/(a[j+1]-a[j])
  for h in range(2):
   for k in range(2):
    rows.extend(i*n+np.arange(n));cols.extend(h*n+j+k)
    vals.extend((.9 if i==h else .1)*(d if k else 1-d))
 M=coo_matrix((vals,(rows,cols)),shape=(2*n,2*n)).tocsr()
 B=(eye(2*n)-M).tolil()
 B[:,0]=1
 z=spsolve(B.tocsc(),np.array(f,float).ravel()/S)
 print('solver guess',z[0],flush=True)
 z[0]=0
 return [[int(round(x*S)) for x in row] for row in z.reshape(2,n)]
def upper_bound(A,T,f,H):
 worst=-10**90
 for i in range(2):
  J=[9*h+k for h,k in zip(H[i],H[1-i])]
  t=T[i]
  for j,x in enumerate(t):
   l=min(bis(A,x)-1,len(A)-2)
   assert 0<=x<=A[-1] and A[l]<=x<=A[l+1]
   d=A[l+1]-A[l]
   E=J[l]*d+(x-A[l])*(J[l+1]-J[l])
   worst=max(worst,f[i][j]-H[i][j]-((-E)//(10*d)))
   if j==0:continue
   assert x>=t[j-1]
   while A[l]>t[j-1]:
    den=x-t[j-1]
    term=(H[i][j]-f[i][j])*(A[l]-t[j-1])+(H[i][j-1]-f[i][j-1])*(x-A[l])
    worst=max(worst,-((10*term-J[l]*den)//(10*den)))
    l-=1
 return F(worst,S)
def run(ga,ir,up,flow,name):
 r=rates[ga][ir]
 z=load(ga,r)
 A=z[0]
 T=[[r*(x//100000)+(Q*(4+2*i)//5-z[(1 if up else 3)+i][j]) for j,x in enumerate(A)] for i in range(2)]
 f=[[flow(i,x) for x in A] for i in range(2)]
 path=root/('p%d_%d%d_%s.txt'%(ga,ir,up,name))
 if '--generate' in sys.argv:
  h=solve(A,T,f)
  path.write_text(''.join('%d %d\n'%v for v in zip(*h)))
 H=list(zip(*[list(map(int,r.split())) for r in path.read_text().splitlines()]))
 assert len(H)==2 and len(H[0])==len(A)
 val=upper_bound(A,T,f,H)
 print('bound',ga,ir,up,name,float(val),val,flush=True)
 return val
def bracket(ga):
 for ir in (0,1):
  sign=1-2*ir
  val=run(ga,ir,1-ir,lambda i,x:sign*x*S//Q+1,'mean')
  assert val<sign*F(56250,rates[ga][ir]-92000)
  assert val<sign*F({2:("4.707984","4.739435"),3:("4.773925","4.805145"),4:("4.858611","4.881630"),5:("4.935976","4.961501")}[ga][ir])
if __name__=='__main__':
 for ga in (int(x) for x in sys.argv[1:] if x.isdigit()):bracket(ga)
