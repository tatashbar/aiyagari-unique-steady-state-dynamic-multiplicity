from mpmath import mp
mp.dps=50
import sys
sys.path.insert(0,'certificates')
from params import A0,y,a,r,d,beta,s
def real(f):return mp.mpf(f.numerator)/f.denominator
a,r,d,beta,s=map(real,[a,r,d,beta,s]); y=list(map(real,y)); A0=list(map(real,A0))
def spell(t,x):
 j=max(0,-t); A=A0[j]; H=P=1; N=D=0; steps=[]
 for i in range(j,4):
  v=x(t+i); W=v**a; R=d+(r-d)*W/v; G=mp.sqrt(beta*R)
  if i>j: H*=G;P*=R
  else:N=A*R
  Y=W*y[i]+(mp.mpf(["-.0102",".0121","0","0"][i]) if t+i==0 else 0)
  N+=Y/P;D+=H/P
  steps.append((R,Y,H))
 C=N/D;out=[]
 for R,Y,h in steps[:-1]:
  A=A*R+Y-h*C;out.append(A)
 return out
def E(n,x):
 return sum(spell(t,x)[n-max(t,0)-1] for t in range(n-3,n))-s*x(n)
def cy(H,L):
 def x(t):return [H,L][t%2]
 return [E(n,x) for n in [4,5]]
c=mp.findroot(cy,(1.152,.855))
print([mp.nstr(x,26) for x in c]);print(mp.inverse(mp.jacobian(cy,c)))
for mode in range(2):
 def fun(*arr):
  x=lambda t: ([1]+list(arr))[t] if t<=len(arr) else c[(t+mode)%2]
  return [E(n,x) for n in range(1,len(arr)+1)]
 init=[c[(t+mode)%2] for t in range(1,10)]
 xx=mp.findroot(fun,tuple(init))
 print([mp.nstr(x,18) for x in xx])
