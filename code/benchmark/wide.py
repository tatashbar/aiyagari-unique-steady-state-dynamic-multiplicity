"""Verify household consumption on continuous assets by Bernstein tests."""
from pathlib import Path
from bisect import bisect_right as bis
from math import comb
from fractions import Fraction as F
if not __debug__:raise RuntimeError('enable assertions')
Q=10**14
S=10**12
rates={2:(103900,103902),3:(103733,103736),4:(103552,103555),5:(103360,103364)}
root=Path(__file__).resolve().parent
def load(ga,r):
 rows=[list(map(int,x.split())) for x in (root/('R%d_%d.txt'%(ga,r))).read_text().splitlines()]
 assert all(len(row)==5 for row in rows)
 return list(zip(*rows))
def interp(a,c,x,up=False):
 i=min(bis(a,x)-1,len(a)-2)
 assert a[i]<=x<=a[i+1]
 z=(x-a[i])*(c[i+1]-c[i]);d=a[i+1]-a[i]
 return c[i]+((z+d-1)//d if up else z//d)
def verify(ga,r):
 a,L0,L1,U0,U1=load(ga,r)
 assert a[-1]==Q*{103733:190,103902:190,103552:150,103736:150,103360:140,103555:140}[r]
 assert a[0]==0 and all(x%100000==0 for x in a)
 assert all(x<y for x,y in zip(a,a[1:]))
 for low,high in [(L0,U0),(L1,U1)]:
  assert all(0<l<=u and u-l<=Q//100000 for l,u in zip(low,high))
 pieces=0
 binom=[comb(ga,j) for j in range(ga+1)]
 def pw(x,X):
  return [b*x**(ga-j)*X**j for j,b in enumerate(binom)]
 for side,low,high in [(-1,L0,L1),(1,U0,U1)]:
  for p,y,c in [(9,8,low),(1,12,high)]:
   v=[x//100000*r+y*(Q//10)-z for x,z in zip(a,c)]
   assert 0<=v[0] and v[-1]<=a[-1]
   b=24*r*side
   h=25*100000*10*side
   for k in range(len(a)-1):
    v0,v1=v[k],v[k+1]
    assert 0<=10000*(v1-v0)<=9999*(a[k+1]-a[k]),('slope',k)
    if side==1 and v1==0:continue
    j=min(bis(a,v0)-1,len(a)-2)
    while True:
     w0=max(v0,a[j])
     w1=min(v1,a[j+1])
     D=v1-v0 or 1
     W=a[j+1]-a[j]
     def vertex(w,i):
      X=(c[k]*(v1-w)+c[k+1]*(w-v0)) if v0!=v1 else c[k+i]
      Z=low[j]*(a[j+1]-w)+low[j+1]*(w-a[j])
      T=high[j]*(a[j+1]-w)+high[j+1]*(w-a[j])
      return X*W,Z*D,T*D
     x,z,t=vertex(w0,0)
     X,Z,T=vertex(w1,1)
     px,pz,pt=pw(x,X),pw(z,Z),pw(t,T)
     cr=[0]*(2*ga+1)
     for i,(q,l) in enumerate(zip(px,pz)):
      V=b*q*p-h*l
      U=b*q*(10-p)
      for j1,(m,n) in enumerate(zip(pt,pz)):
       cr[i+j1]+=V*m+U*n
     assert min(cr)>=0, ('Euler',side,p,k,j,a[k]/Q,v0/Q,v1/Q,[v/max(map(abs,cr)) for v in cr])
     pieces+=1
     if w1==v1:break
     j+=1
 print('PASS',ga,r,'/100000,',len(a),'nodes,',pieces,'pieces',flush=True)
if __name__=='__main__':
 import sys
 for ga in (map(int,sys.argv[1:]) if len(sys.argv)>1 else rates):
  for r in rates[ga]:verify(ga,r)
