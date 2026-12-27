"""Log energy bound, using integer intervals and candidate Poisson potentials."""
import sys
from functools import lru_cache
from math import isqrt
import moments as m
from moments import Q,S,L,U,R,F,bis,interp,root
if not __debug__:raise RuntimeError('enable assertions')
G=10**13
class I:
 def __init__(s,a,b=None):
  if b is None:
   n=F(str(a))*G;s.l=n.numerator//n.denominator;s.h=-((-n.numerator)//n.denominator)
  else:s.l=a;s.h=b
  assert s.l<=s.h
 def __add__(s,o):return I(s.l+o.l,s.h+o.h)
 def __sub__(s,o):return I(s.l-o.h,s.h-o.l)
 def __mul__(s,o):
  v=(s.l*o.l,s.l*o.h,s.h*o.l,s.h*o.h)
  return I(min(v)//G,-(-max(v)//G))
 def __truediv__(s,o):
  assert o.l>0
  return s*I(G*G//o.h,-(-G*G//o.l))
 def sq(s):
  x=s.l*s.l;y=s.h*s.h
  return I(0 if s.l<=0<=s.h else min(x,y)//G,-(-max(x,y)//G))
one=I(1);two=I(2);four=I(4);k=I('.012');t=I('.82');beta=I('.96');d=I('.92');rs=I(I('1.04044').l,I('1.04049').h)
@lru_cache(None)
def wage(v):
 l,h=G//2,2*G
 w=(G+v)**9*G**16
 while h-l>1:
  z=(h+l)//2
  if z**25<=w:l=z
  else:h=z
 assert l**25<=w<h**25
 return I(l,h)
@lru_cache(None)
def sec(v):
 if not v:return I('.36'),I('.64')
 z=I(v,v)
 return (wage(v)-one)/z if v>0 else (one-wage(v))/(I(-v,-v)), (one-wage(v)/(one+z))/z if v>0 else (wage(v)/(one+z)-one)/I(-v,-v)
def prices(x,y):
 # Both secant ratios decrease in v.
 v=I(x,y)
 f=I(sec(y)[0].l,sec(x)[0].h)
 e=(rs-d)*I(sec(y)[1].l,sec(x)[1].h)
 r=d+(rs-d)*I((wage(y)/I(G+y,G+y)).l,(wage(x)/I(G+x,G+x)).h)
 C=k*r*(r-beta*rs)
 return v,f,e,r,C,two*k*r,four*C
def cost(i,a,b,priceset):
 j=1+i
 lo=interp(U[0],U[j],a,False)-(5*a+99999)//100000
 hi=interp(L[0],L[j+2],b,True)+(5*b+99999)//100000
 c=I(lo*G//Q,-(-hi*G//Q))
 ell=I(F(4+2*i,5));asset=I(a*G//Q,b*G//Q)
 A=one+k;AA=one+two*k;T=one-t*c
 H=0
 for v,f,e,r,C,rk,C4 in priceset:
  M=f*ell-e*asset
  B=e*v*T-rk
  E=rk*M+e*c*T
  aa=A-B.sq()/C4
  dx=I(0)-AA*M-two*B*E/C4
  ff=k*M.sq()-E.sq()/C4
  cv=c*v
  # nonnegativity of the discriminant margin of the quadratic in z
  bb=four*aa*c.sq()-two*dx*cv
  cc=dx.sq()-four*aa*ff
  det=bb.sq()-four*cv.sq()*cc
  assert aa.l>0 and bb.l>0 and det.l>0,(i,a/Q,v.l/G,aa.l/G,bb.l/G,det.l/G)
  h=-(-2*cc.h*S//(bb.l+isqrt(det.l*G)))
  H=max(H,h)
 # Any larger H works on the domain c+v*z>0.
 assert H>=0
 return H
def envelopes():
 P=[prices(j*G//200,(j+1)*G//200) for j in range(-4,30)]
 for v,f,e,r,*other in P:
  assert (e*t*I('.5625')/(rs-d)).l>I('.262').h
 bins=list(range(0,40*Q,Q//40))+list(range(40*Q,140*Q,Q//4))+[140*Q]
 Y=[]
 for i in range(2):
  W=[]
  for a,b in zip(bins,bins[1:]):
   h=cost(i,a,b,P if a<40*Q else P[:12])
   W.append(max(h,100*S if a>=40*Q else 0))
  j=min(range(len(W)),key=W.__getitem__)
  low=[0]*len(W);high=[0]*len(W)
  for z in range(j,-1,-1):low[z]=max(W[z],low[z+1])
  for z in range(j+1,len(W)):high[z]=max(W[z],high[z-1])
  Y.append((low,high))
  print('bins',i,'min at',bins[j]/Q, 'peak costs',W[0]/S,max(W)/S,flush=True)
 return bins,Y
def certify(ir,bins,Y):
 Z=[L,U][ir]
 n=bis(Z[0],140*Q);A=Z[0][:n]; assert A[-1]==140*Q
 T=[[R[ir]*(x//100000)+(Q*(4+2*i)//5-Z[(1 if ir else 3)+i][j]) for j,x in enumerate(A)] for i in range(2)]
 from bisect import bisect_left
 grid=[];J=[[],[]]
 for j,x in enumerate(A):
  count=(4 if x>Q//2 else 1) if j else 1
  for u in range(1,count+1):
   grid.append(4*(A[j-1]*(count-u)+x*u)//count)
   for i in (0,1):
    J[i].append(4*(T[i][j-1]*(count-u)+T[i][j]*u)//count)
 n=len(grid)
 K=[[bisect_left(grid,x) if ir else bis(grid,x)-1 for x in row] for row in J]
 assert all(0<=x<n for row in K for x in row)
 f=[[Y[i][ir][min(bis(bins,x//4)-1,len(bins)-2)] for x in grid] for i in range(2)]
 path=root/('energy%d.txt'%ir)
 if '--generate' in sys.argv:
  h=m.solve(grid,[[grid[k] for k in row] for row in K],f)
  path.write_text(''.join('%d %d\n'%v for v in zip(*h)))
 H=list(zip(*[list(map(int,r.split())) for r in path.read_text().splitlines()]))
 assert len(H)==2 and len(H[0])==n
 val=F(max(10*(f[i][j]-H[i][j])+9*H[i][k]+H[1-i][k] for i in (0,1) for j,k in enumerate(K[i])),10*S)
 print('Poisson cost',ir,val,float(val),flush=True)
 return val
if __name__=='__main__':
 bins,Y=envelopes()
 z=sum(certify(i,bins,Y) for i in range(2))
 print('Total',float(z))
 assert z<F('.239')
 assert (d+(rs-d)*(wage(15*G//100)/I('1.15'))).l>I('1.03').h
 assert F('.012')/F('.03')<=F('.4')
 assert F('.078')*140<11 and F('.078')*F('.82')/F('.04')<2
 assert F(121)/(F('2.4')**2*F('.7'))<100
 assert F('.239')+2*F('.0005')<F('.262')
 print('PASS: nonlinear loss below .240, clearing contribution above .262')
 assert (F('.12049')*F('.64')/F('.080'))**25 < F('.98')**41
 assert F('.5625')/F('.12044')<F('4.68')
 assert F('1.13')*F('4.68')+1<7
 assert F('.080')*F('.82')*F('4.68')<14*F('.022')
 print('PASS: global residual comparison on the certified corridor')
