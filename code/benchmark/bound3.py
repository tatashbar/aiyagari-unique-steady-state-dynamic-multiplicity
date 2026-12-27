"""Bounds from stationary law with R > 1.03733 for CRRA 3, on an integer lattice. NumPy used solely to propose upper-bound arrays."""
from fractions import Fraction as Q
from math import cbrt
from bisect import bisect_right,bisect_left
from functools import lru_cache
if not __debug__: raise RuntimeError('enable assertions')
def icbrt(n):
 a=int(cbrt(n))
 while a**3>n:a-=1
 while (a+1)**3<=n:a+=1
 assert a**3<=n<(a+1)**3
 return a
P=10**10
U=P//50
M=184
A=list(range(0,(M+1)*U,U))
K=Q(27*25,146)
assert K==Q('.36')/((1-Q('.36'))*(1/Q('.96')-Q('.92')))
assert A[-1]<P*K*Q('.8')
x0=P*107//100
assert ( (1/Q('.96')-Q('.92'))/(Q('1.03733')-Q('.92')) )**25 < Q(x0,P)**16
@lru_cache(None)
def price(x):
 assert P<=x<=5*P
 n=x**9*P**16
 l=P;h=2*P
 while h-l>1:
  a=(h+l)//2
  if a**25<=n:l=a
  else:h=a
 assert l**25<=n<h**25
 r=92*P//100+73*l*P//(600*x)
 R=92*P//100+(73*h*P+600*x-1)//(600*x)
 g=icbrt(24*r*P**2//25);G=1+icbrt(24*R*P**2//25)
 f=92*x//100+73*l//216
 F=92*x//100+1+(73*h//216)+1
 return l,h,r,R,g,G,f,F
def tangent(Z,H):
 assert H<=940
 def t(x):return P+H*(x-P)//1000
 assert price(t(Z))[2]+price(t(Z))[4]>P+H*P//1000

 # Integrate the lower derivative, restarting with exact gap at each left node.
 for x in range(P,Z,P//1000):
  y=x+P//1000
  a=t(x);b=t(y)
  wa,wh,_,ra,_,_,_,fa=price(a)
  _,_,rb,_,gb,_,_,_=price(b)
  _,_,ry,_,_,_,_,fy=price(y)
  gap=(price(x)[6]-a)*price(a)[4]-(fa-t(a))*P if x>P else 0
  h=Q(H,1000)
  der=Q(gb,P)*(Q(ry,P)-h)-h*(Q(ra,P)-h)-Q(24,25)*Q(16,25)*Q(73,600)*h*Q(wh*P,a*a)*Q((fy-b)*P,3*gb**2)
  assert ry*1000>=H*P and gap>=0 and gap+der*P*P/1000>0,(x,der,gap)
 print('Tangent passed',Z,H,flush=True)
def preliminary():
 assert price(5*P)[7]-5*P < P/K
 assert price(47*P//10)[7]-5*P < Q('.8')*P/K
 t=[47*P//10]
 for j in range(25):t.append(P+(t[-1]-P)*921//1000)
 v=8*P//10
 for x,y in zip(t[-2::-1],t[:0:-1]):v=min(8*price(x)[0]//10,v*P//price(y)[5])
 assert v>P
def threshold(V,z,up=False):
 w,W,r,R,g,G,_,_=price(z)
 top=10*P*25
 r=r if up else R
 return [[x+icbrt(top*a**3*b**3//(24*r*(9*b**3+a**3)))+up for x,a,b in zip(A,V[i],V[1-i])] for i in range(2)]
def cash(z,up=False):
 w,W,r,R,*_=price(z)
 if up:r,w=R,W
 c=[(x*r+up*(P-1))//P for x in A]
 return [[m+x for x in c] for m in [(y*w+4*up)//5 for y in (4,6)]]
def cv(S,x,p):
 i=bisect_left(S,x)
 if i==0:return x
 if i>M:return S[-1]-A[-1]+(x-S[-1])*p//P
 return x-A[i]+U*(S[i]-x)//(S[i]-S[i-1])
def update(V,z,v,p):
 S=threshold(V,z)
 assert all(all(b>a>0 for a,b in zip(row,row[1:])) for row in S)
 return [[cv(row,x,p) for x in m] for row,m in zip(S,cash(v))]
from pathlib import Path
def supersolution(Z):
 global A
 orig=A
 step=2500
 A=list(range(0,368*P//100+1,P//step))
 m=cash(Z,True);l=cash(Z)
 name=Path(__file__).with_name('u%d.txt'%(Z//10000))
 if not name.exists():
  import numpy as np
  M1=np.array(m)/P;L1=np.array(l)/P
  V=M1
  x=np.array(A)/P
  for j in range(3000):
   D=x+(.9/V**3+.1/V[::-1]**3)**(-1/3)/(price(Z)[4]/P)+3e-9
   D=np.maximum.accumulate(D,axis=1)
   i=np.array([np.searchsorted(row,line,side='right') for row,line in zip(D,L1)])
   k=np.minimum(i,len(A)-1)
   thresh=np.take_along_axis(D,k,axis=1)
   save=np.maximum(0,np.maximum((i-1)/step,np.minimum(x[k],x[k]+L1-thresh)))
   W=M1-save+3e-9
   if abs(W-V).max()<1e-11:break
   V=W
  V=np.rint(V*P).astype(int)
  name.write_text(''.join('%d %d\n'%(v,w) for v,w in V.T))
 V=list(zip(*[map(int,line.split()) for line in name.read_text().splitlines()]))
 assert len(V)==2 and len(V[0])==len(A)==len(V[1]) and min(map(min,V))>0
 D=threshold(V,Z,True)
 for r0,q,k in zip(D,V,m):
  for a,b in zip(q,k):
   t=b-a
   if t>0:
    j=(t+P//step-1)//(P//step)
    assert j<len(A) and r0[j]-A[j]<=a, (j,r0[j]-A[j]-a)
  for i in range(1,len(r0)):r0[i]=max(r0[i],r0[i-1])
 A=orig
 return [row[::step//500] for row in D]
DEN=10**19
UNIT=P//500
def laws(D,B):
 prev=[{0:DEN//2},{0:DEN//2}]
 ans={}
 for i in range(len(B)-1,0,-1):
  ans[i]=prev
  if i==1:break
  w,_,r,*_=price(B[i])
  nxt=[{},{}]
  for k,(law,row,y) in enumerate(zip(prev,D,(4,6))):
   m=y*w//5
   for j,mass in law.items():
    q=max(0,bisect_right(row,m+r*UNIT*j//P)-1)
    for l,v in enumerate(nxt):v[q]=v.get(q,0)+mass*(9 if l==k else 1)
  for v in nxt:
   for j in v:v[j]//=10
   v[0]=v.get(0,0)+DEN//2-sum(v.values())
  prev=nxt
 return ans
def resid(S,z,v,p,law):
 w,_,r,_,_,_,_,f=price(v)
 C=G=0
 for row,y,state in zip(S,(4,6),law):
  m=y*w//5
  for j,mass in state.items():
   a=UNIT*j
   C+=mass*cv(row,m+a*r//P,p)
   G+=mass*a
 n,d=K.numerator,K.denominator
 return n*(f-z)*P*P*DEN-d*C*P*P-p*r*(v*n*DEN-G*d)
def force(Z0,u,H):
 Z=int(P*Q(str(Z0)));u=int(P*Q(str(u)))
 r=price(Z)[2]
 p=P-icbrt(24*P**5//(25*r*r))-1
 p=max(0,p)
 t=[u]
 for _ in range(175):t.append(P+(t[-1]-P)*H//1000)
 V=[[8*P//10]*len(A)]*2
 for x,y in zip(t[-2::-1],t[:0:-1]):V=update(V,y,x,p)
 low=Z0<2.5
 if low:
  assert p>0
  D=supersolution(Z)
 N=85;B=[u]+[P]*N
 for k in range(28 if low else 1):
  W=laws(D,B) if low else {j:[{0:DEN//2}]*2 for j in range(1,N+1)}
  z=u;V0=V
  changed=False
  for i in range(1,N+1):
   S=threshold(V0,z);law=W[i]
   def gap(v):return resid(S,z,v,p,law)
   if gap(Z)<0:
    print('PASS',Z0,'to',u/P,H,k,i,flush=True)
    return True
   a=x0;b=Z;ga=gap(a);gb=gap(b)
   if ga>=0:break
   for j in range(4):
    v=a-ga*(b-a)//(gb-ga)
    if v<=a or v>=b:break
    f=gap(v)
    if f<0:a,ga=v,f
    else:b,gb=v,f
   if b-a>1000 and gap(b-1000)<0:a=b-1000
   if a<=x0:break
   assert gap(a)<0
   if a>B[i]:B[i]=a;changed=True
   V0=update(V0,z,B[i],p)
   z=B[i]
  if not changed:break
 print('FAIL',Z0,u/P,H,k,i,flush=True)
 return False

def main():
 preliminary()
 for x,h in [(500,921),(300,925),(200,930),(160,933),(146,935)]:
  tangent(x*P//100,h)
 caps=[5,3.75,3,2.75,2.5,2.25,2.,1.85,1.75,1.65,1.6,1.55,1.51,1.48,1.46,1.44,1.43,1.42]
 for x,y in zip(caps,caps[1:]):
  assert force(x,y,921 if x>3 else 925 if x>2 else 930 if x>1.6 else 933 if x>1.46 else 935)
if __name__=='__main__': main()
