"""Exact upper and lower stationary laws for the scaled common-unit comparison.
The argument is in Sections 20.4 and 20.5 of the paper. The C++ generator is needed only for proposing witnesses."""
from bounds import Q,bis,interp,load,rates,root,F
from bisect import bisect_left
from functools import lru_cache
import sys
if not __debug__:raise RuntimeError("enable assertions")
D=10**22
def make(A,J,sign):
 import subprocess
 v=str(len(A)-1)+' '+str(sign)+'\n'+'\n'.join(' '.join(map(str,row)) for row in J)
 out=subprocess.check_output([root/'fast'],input=v.encode())
 return list(zip(*(map(int,row.split()) for row in out.splitlines())))
@lru_cache(None)
def law(ga,ir):
 assert ga in (3,4,5) and ir in (0,1)
 r=rates[ga][ir]
 z=load(ga,r)
 X=z[0];id=1 if ir else 3
 A=list(range(0,15*Q,Q//4000))+list(range(15*Q,25*Q,Q//2000))+list(range(25*Q,40*Q,Q//1000))+list(range(40*Q,55*Q,Q//100))+list(range(55*Q,X[-1],Q//20))+[X[-1]]
 s=[[r*(x//100000)+(4+2*i)*Q//5-interp(X,z[id+i],x,not ir) for x in A] for i in (0,1)]
 n=len(A)-1
 assert all(0<=t[0]<=t[-1]<=A[-1] and all(x<=y for x,y in zip(t,t[1:])) for t in s)
 # q_i(x)=Pr[Y=i, a>x]; terminal 0, index -1 means 1/2
 if ir:
  J=[[bis(t,x)-1 for x in A[:-1]] for t in s]
 else:
  J=[[(-1 if t[0]>x else min(n,bis(t,x))) for x in A[:-1]] for t in s]
 sign=1 if ir else -1
 path=root/('q%d_%d.txt'%(ga,ir))
 if '--generate' in sys.argv:
  q=make(A,J,sign)
  path.write_text(''.join('%d %d\n'%row for row in zip(*q)))
 q=list(zip(*[list(map(int,row.split())) for row in path.read_text().splitlines()]))
 assert len(q)==2 and len(q[0])==n
 q=[list(row)+[0,D//2] for row in q]
 assert max(sign*(9*q[i][J[i][k]]+q[1-i][J[1-i][k]]-10*q[i][k]) for i in range(2) for k in range(n))<0
 if ir:
  q=[list(row[:-1]) for row in q]
  for row in q:
   last=D//2
   for j in range(n):row[j]=last=min(last,row[j])
   assert last>=0
 else:
  q=[list(row[:-1]) for row in q]
  for row in q:
   last=0
   for j in reversed(range(n)):row[j]=last=max(last,row[j])
   assert last<=D//2
 weights=[]
 for row in q:
  if ir:weights.append([D//2-row[0]]+[a-b for a,b in zip(row,row[1:])])
  else:weights.append([D//2-row[1]]+[a-b for a,b in zip(row[1:],row[2:])]+[0])
  assert min(weights[-1])>=0 and sum(weights[-1])==D//2 and len(weights[-1])==len(A)
 return A,weights
def majorize(ga,edges,cost,scaled=False):
 """Upper expectation of a step cost. Edges are asset thresholds in units Q.
 By default assets are unscaled stationary wage units. For scaled=True
 assets are multiplied by rho(R). Endpoints belong to the right bin,
 except the last. Costs are integers in caller's units.
 """
 assert edges[0]==0 and all(a<b for a,b in zip(edges,edges[1:]))
 assert all(len(row)==len(edges)-1 and all(type(x)==int for x in row) for row in cost)
 A,L=law(ga,0);B,U=law(ga,1)
 assert edges[-1]>=A[-1] and A[-1]==B[-1]
 m=100000+3*(rates[ga][1]-rates[ga][0])
 den=m if not scaled else 100000
 total=0
 for i,row in enumerate(cost):
  total+=row[0]*(D//2)
  low=high=0
  Plow=Phigh=D//2
  for x,c0,c1 in zip(edges[1:-1],row,row[1:]):
   if c1==c0:continue
   while low<len(A) and A[low]*100000<x*den:
    Plow-=L[i][low];low+=1
   while high<len(B) and B[high]*m<x*100000:
    Phigh-=U[i][high];high+=1
   assert 0<=Plow<=Phigh<=D//2
   total+=(c1-c0)*(Phigh if c1>c0 else Plow)
 return F(total,D)

def test(ga):
 for ir in (0,1):
  A,W=law(ga,ir)
  mean=F(sum((x+y)*a for x,y,a in zip(*W,A)),D*Q)
  print('PASS',ga,ir,len(A),'mean',float(mean),'demand',.5625/(rates[ga][ir]/1e5-.92),'high tail',[(t,sum(sum(row[bisect_left(A,t*Q):]) for row in W)/D) for t in (35,40,45,50)],flush=True)
if __name__=='__main__':
 for ga in ([int(x) for x in sys.argv[1:] if x.isdigit()] or [3,4,5]):test(ga)
