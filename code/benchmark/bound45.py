"""Additional nonlinear capital bounds at curvatures four and five."""
import bound3 as base
from bound3 import cash, P, Q, A, K, lru_cache

def irt(n,d):
 a=int(n**(1/d))
 while a**d>n:a-=1
 while (a+1)**d<=n:a+=1
 assert a**d<=n<(a+1)**d
 return a

def certify(d,Z0,x0,h,H):
 X=P*x0//100
 a=Q(73,600)/(Q(Z0,100000)-Q(92,100))
 assert a**25 < Q(X,P)**16
 @lru_cache(None)
 def price(x):
  w,W,r,R,_,_,f,F=base.price(x)
  g=irt(24*r*P**(d-1)//25,d)
  G=1+irt(24*R*P**(d-1)//25,d)
  return w,W,r,R,g,G,f,F

 def tangent(Z,h):
  def t(x):return P+h*(x-P)//1000
  assert price(t(Z))[2]+price(t(Z))[4]>P+h*P//1000
  for x in range(P,Z,P//1000):
   y=x+P//1000
   a=t(x);b=t(y)
   _,wh,_,ra,_,_,_,fa=price(a)
   gb=price(b)[4]
   ry,fy=price(y)[2],price(y)[7]
   gap=(price(x)[6]-a)*price(a)[4]-(fa-t(a))*P if x>P else 0
   H=Q(h,1000)
   der=Q(gb,P)*(Q(ry,P)-H)-H*(Q(ra,P)-H)-Q(24,25)*Q(16,25)*Q(73,600)*H*Q(wh*P,a*a)*Q((fy-b)*P**(d-2),d*gb**(d-1))
   assert ry*1000>=h*P and gap>=0 and gap+der*P*P/1000>0,(x,der,gap)
  print('Tangent passed',d,Z,h)
 tangent(5*P,h)
 tangent(3*P,H)
 assert price(5*P)[7]-5*P < P/K
 assert price(47*P//10)[7]-5*P < Q('.8')*P/K
 t=[47*P//10]
 for j in range(45):t.append(P+(t[-1]-P)*h//1000)
 v=8*P//10
 for x,y in zip(t[-2::-1],t[:0:-1]):v=min(8*price(x)[0]//10,v*P//price(y)[5])
 assert v>P,v
 def threshold(V,z):
  r=price(z)[3]
  return [[x+irt(250*P*a**d*b**d//(24*r*(9*b**d+a**d)),d) for x,a,b in zip(A,V[i],V[1-i])] for i in range(2)]
 def update(S,z):
  assert all(all(b>a>0 for a,b in zip(row,row[1:])) for row in S)
  return [[base.cv(row,x,0) for x in m] for row,m in zip(S,cash(z))]
 def force(Z,u,h):
  t=[u]
  for _ in range(220):t.append(P+(t[-1]-P)*h//1000)
  V=[[8*P//10]*len(A)]*2
  for x,y in zip(t[-2::-1],t[:0:-1]):V=update(threshold(V,y),x)
  z=u
  for j in range(170):
   S=threshold(V,z)
   assert all(all(b>a>0 for a,b in zip(row,row[1:])) for row in S)
   def residual(v):
    cost=sum(base.cv(row,m[0],0) for row,m in zip(S,cash(v)))
    return 2*K*(price(v)[7]-z)-cost
   if residual(Z)<0:
    print('PASS',d,Z,u,h,j+1)
    return True
   if residual(X)>=0:break
   a=X;b=Z
   for _ in range(18):
    v=(a+b)//2
    if residual(v)<0:a=v
    else:b=v
   if a<=X:break
   assert residual(a)<0
   z=a
   V=update(S,z)
  print('FAIL',d,Z,u,h,j+1)
  return False
 caps=[500,375,325,300]+([290,285,280,275,273,272,271] if d==4 else [295,290,288,286])
 for x,y in zip(caps,caps[1:]):
  assert force(x*P//100,y*P//100,h if x>300 else H)

if __name__=='__main__':
 certify(4,103552,110,930,935)
 certify(5,103360,113,935,941)
