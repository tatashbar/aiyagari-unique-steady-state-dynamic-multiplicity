"""Arbitrary interval costs and worked stationary bounds for the two-state gamma=2 chain."""
from bounds import *
from tails import tails,D
from functools import lru_cache
from bisect import bisect_left
L,U=[load(2,r) for r in rates[2]]
@lru_cache(None)
def law(ir):
 A,W,m=tails(2,ir,ir,4)
 assert A[-1]==440*Q
 return A,W
def majorize(edges,cost):
 # Actual assets in [0,110]. edges includes both ends, units Q.
 # cost[i][j] is an upper bound on bin [edges[j], edges[j+1]]
 # in exact integer units chosen by caller. For arbitrary costs use Jordan
 # decomposition into a decreasing and an increasing component.
 assert edges[0]==0 and edges[-1]==110*Q and all(a<b for a,b in zip(edges,edges[1:]))
 assert all(len(row)==len(edges)-1 and all(type(z)==int for z in row) for row in cost)
 total=0
 for i,row in enumerate(cost):
  A,lower=law(0);B,upper=law(1)
  total+=row[0]*(D//2)
  low=high=0
  Plow=Phigh=D//2
  for x,c0,c1 in zip(edges[1:-1],row,row[1:]):
   if c1==c0:continue
   while A[low]<4*x:
    Plow-=lower[i][low];low+=1
   while B[high]<4*x:
    Phigh-=upper[i][high];high+=1
   assert 0<=Plow<=Phigh<=D//2
   total+=(c1-c0)*(Phigh if c1>c0 else Plow)
 return F(total,D)
def c_bounds(i,a,b):
 assert 0<=a<=b<=110*Q
 return (interp(U[0],U[1+i],a)-((2*a+99999)//100000),
         interp(L[0],L[3+i],b,True)+((2*b+99999)//100000))
def test():
 A,Upp=law(1)
 for x,B in [(35,'5.29e-7'),(40,'1.32e-8'),(45,'1.96e-10'),(50,'1.68e-12')]:
  tail=F(sum(sum(row[bisect_left(A,4*x*Q):]) for row in Upp),D)
  assert tail<F(B)
 edges=list(range(0,110*Q+1,Q//100))
 def costs(i,a,b):
  _,c=c_bounds(i,a,b)
  y=(4+2*i)*(56250*Q//5)
  z=max(abs(11900*a-y),abs(11902*b-y))
  return (S*c**3//Q**3+1,
          S*c**3*(11902*b)**2//(Q**3*(56250*Q)**2)+1,
          S*c**3*z*z//(Q**3*(56250*Q)**2)+1)
 f=[[costs(i,x,y) for x,y in zip(edges,edges[1:])] for i in range(2)]
 for k in range(3):
  val=majorize(edges,[[t[k] for t in row] for row in f])/S
  print('upper',k,float(val))
  assert val<F(('1.823','5.385','1.975')[k])
if __name__=='__main__':test()
