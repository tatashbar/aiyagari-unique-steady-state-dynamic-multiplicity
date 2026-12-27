"""Exact tail inequalities on predetermined grids. --generate uses scipy for discovery."""
from bounds import *
from bisect import bisect_left
import sys
D=10**22
def make(A,J,sign):
 import numpy as np
 from scipy.sparse import coo_matrix,eye
 from scipy.sparse.linalg import splu
 n=len(A)-1
 M=[];N=[];V=[]
 b=np.zeros(2*n)
 for i in range(2):
  for j in range(2):
   w=9 if i==j else 1
   for k,l in enumerate(J[j]):
    if l==-1:b[n*i+k]+=w/20
    elif l<n:M.append(n*i+k);N.append(n*j+l);V.append(w/10)
 mat=eye(2*n,format='csc')-coo_matrix((V,(M,N)),shape=(2*n,2*n)).tocsc()
 lu=splu(mat)
 z=lu.solve(b)
 q=[[int(round(t*D)) for t in row]+[0,D//2] for row in z.reshape(2,n)]
 res=np.asarray([sign*50+(9*q[i][J[i][k]]+q[1-i][J[1-i][k]]-10*q[i][k])/10 for i in range(2) for k in range(n)])
 delta=lu.solve(res)
 return [[a+round(b) for a,b in zip(row,dr)] for row,dr in zip(q,delta.reshape(2,n))]
def tails(ga,ir,up,refine=1):
 r=rates[ga][ir]
 z=load(ga,r)
 X=z[0];id=1 if up else 3
 A=[refine*X[0]]
 s=[[refine*((4+i*2)*Q//5-z[id+i][0])] for i in (0,1)]
 for j in range(1,len(X)):
  for k in range(1,refine+1):
   x=(refine-k)*X[j-1]+k*X[j];A.append(x)
   for i in (0,1):
    s[i].append(r*(x//100000)+refine*((4+2*i)*Q//5)-(refine-k)*z[id+i][j-1]-k*z[id+i][j])
 n=len(A)-1
 # q_i(x)=Pr[Y=i, a>x]; terminal 0, index -1 means 1/2
 if up:
  J=[[bis(t,x)-1 for x in A[:-1]] for t in s]
 else:
  J=[[(-1 if t[0]>x else min(n,bis(t,x))) for x in A[:-1]] for t in s] # first k with s> x, forces a>A[k] sufficient
 sign=1 if up else -1
 path=root/('tails%d_%d%d%d.txt'%(ga,ir,up,refine))
 if '--generate' in sys.argv:
  q=make(A,J,sign)
  path.write_text(''.join('%d %d\n'%row for row in zip(*q)))
 q=list(zip(*[list(map(int,row.split())) for row in path.read_text().splitlines()]))
 assert len(q)==2 and len(q[0])==n
 q=[list(row)+[0,D//2] for row in q]
 assert max(sign*(9*q[i][J[i][k]]+q[1-i][J[1-i][k]]-10*q[i][k]) for i in range(2) for k in range(n))<0
 if up:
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
  if up:weights.append([D//2-row[0]]+[a-b for a,b in zip(row,row[1:])])
  else:weights.append([D//2-row[1]]+[a-b for a,b in zip(row[1:],row[2:])]+[0])
  assert min(weights[-1])>=0 and sum(weights[-1])==D//2 and len(weights[-1])==len(A)
 mean=F(sum((x+y)*a for x,y,a in zip(*weights,A)),D*Q*refine)
 print('tail',ga,ir,up,refine,'mean',float(mean),'demand',.5625/(r/1e5-.92),'high tail',[(t,sum(sum(row[bisect_left(A,t*Q*refine):]) for row in weights)/D) for t in (35,40,45,50)],flush=True)
 return A,weights,mean
if __name__=='__main__':
 ga=int(sys.argv[1]);f=int(sys.argv[2])
 for ir in (0,1):
  tails(ga,ir,ir,f)
