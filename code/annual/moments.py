"""Exact Poisson inequalities. --generate uses scipy for discovery only."""
import sys
from bisect import bisect_right as bis
from fractions import Fraction as F
from pathlib import Path
from household import read,verify,S as Q
if not __debug__:raise RuntimeError('enable assertions')
root=Path(__file__).resolve().parent
S=10**10
R=(104044,104049)
def load(r):
 return list(zip(*[list(map(read,x.split())) for x in (root/('R%d.txt'%r)).read_text().splitlines()]))
L,U=map(load,R)
def interp(a,c,x,up):
 i=bis(a,x)-1
 assert a[i]<=x<=a[i+1]
 z=(x-a[i])*(c[i+1]-c[i]);d=a[i+1]-a[i]
 return c[i]+((z+d-1)//d if up else z//d)
def cost(i,x,upper):
 y=Q*(4+2*i)//5
 lo=interp(U[0],U[1+i],x,False)-((5*x+99999)//100000)
 hi=interp(L[0],L[3+i],x,True)+((5*x+99999)//100000)
 assert lo>0
 if upper:
  m=max(0,64*(R[1]-92000)*x-3600000*y)
  z=max(0,5*hi-6*Q)
 else:
  m=max(0,3600000*y-64*(R[0]-92000)*x)
  z=max(0,6*Q-5*lo)
 return S*m**2//(10000000*lo)**2+5*S*z**2//(6*Q)**2+2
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
def run(ir,upper,mean):
 Z=[L,U][ir]
 n=bis(Z[0],140*Q)
 A=Z[0][:n]
 assert A[-1]==140*Q
 T=[[R[ir]*(x//100000)+(Q*(4+2*i)//5-Z[(1 if upper else 3)+i][j]) for j,x in enumerate(A)] for i in range(2)]
 if mean:
  sign=1 if upper else -1
  f=[[sign*x*S//Q+1 for x in A]]*2
 else:
  f=[]
  for i in range(2):
   costs=[cost(i,x,upper) for x in A]
   f.append([max(costs[j],costs[min(n-1,j+1) if upper else max(0,j-1)]) for j in range(n)])
 path=root/('witness%d%d.txt'%(ir,upper))
 if '--generate' in sys.argv:
  h=solve(A,T,f)
  path.write_text(''.join('%d %d\n'%v for v in zip(*h)))
 H=list(zip(*[list(map(int,r.split())) for r in path.read_text().splitlines()]))
 assert len(H)==2 and len(H[0])==n
 val=upper_bound(A,T,f,H)
 print('bound',ir,upper,mean,float(val),val,flush=True)
 return val
if __name__=='__main__':
 for rate in R:verify(rate)
 lo=run(0,True,True)
 hi=run(1,False,True)
 A=run(0,False,False)
 B=run(1,True,False)
 print('sum',float(A+B))
 assert lo<F('4.579')<F(9,16)/(F(R[0],100000)-F('.92'))
 assert -hi>F('4.750')>F(9,16)/(F(R[1],100000)-F('.92'))
 assert A<F('.099') and B<F('.140')
 assert A+B<F('.239')
 # eR/D is increasing in R. g/R=beta, eR*S=alpha.
 assert F('.9798')**2>F('.96')
 assert F('.64')*(1-F(92000,R[1]))/(1-F('.9798'))<F('3.7')
 assert (1+F('3.7')**2/5)*F('.239')<F('.894')<4*F('.36')*F(5,6)
 print('PASS: stationary return bracket and continuous-asset moment test')
