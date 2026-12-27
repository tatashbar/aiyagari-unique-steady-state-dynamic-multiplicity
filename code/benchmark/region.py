"""Global uniqueness of stationary returns for 2 <= curvature <= 5."""
from wide import Q,rates,load,interp,verify
from fractions import Fraction as F
if not __debug__:raise RuntimeError('enable assertions')
def check(g):
 h=g+1
 r,u=rates[h][0],rates[g][1]
 R=F(r,100000);U=F(u,100000)
 A,*L=load(g,r);J,*H=load(h,u)
 B=F(A[-1],Q);assert A[-1]==J[-1]
 beta=F('.96')
 m=1+3*(U-R)
 wage=[F('.8'),F('1.2')]
 assert 1<R<U<1/beta and 3*(R-F('.92'))<1
 def cons(i,x):
  def c(u):
   return [interp(A,L[i+2],-(-Q*x//1) if u else Q*x//1,u)/F(Q),
    m*interp(J,H[i],-(-Q*x//m) if u else Q*x//m,u)/F(Q)-(U-R)*(x+3*wage[i])]
  return min(c(False)),max(c(True))
 for i in (0,1):
  c,C=cons(i,B)
  assert R*B+wage[i]-c <= B
 def root(x,k):
  assert 0<x
  lo=0;hi=Q+1
  while hi**k*x.denominator<=Q**k*x.numerator:hi*=2
  while lo+1<hi:
   t=(lo+hi)//2
   if t**k*x.denominator<=Q**k*x.numerator:lo=t
   else:hi=t
  assert lo>0
  return F(lo,Q)
 gr=root(beta*R,g)
 def test(i,a,b):
  p=F(9-8*i,10)
  y=wage[i];y3=3*y
  c,C0=cons(i,a);c1,C1=cons(i,b)
  s=max(F(0),R*a+y-C0);t=min(B,R*b+y-c1)
  assert s<=t
  z=[(cons(l,s)[0],cons(l,t)[1]) for l in (0,1)]
  M=c-y-(R-gr)*b+gr*y3+c*beta/h
  if M<=0 or c<=0 or min(z[0][0],z[1][0])<=0:return False
  for f in [z[1][0]/z[0][1],z[1][1]/z[0][0]]:
   v=p*f**g+1-p;w=p*f**h+1-p
   d=1-(max(f,1/f)-1)**2/8
   if d<=0:return False
   xi=(p*f**(h+1)+1-p)/(w*root(w,h)*d)
   dh=(1-p)/(min(v,w)*root(v,g))
   if xi*(t+3*wage[0])+dh*F('1.2')>=t+M:return False
  return True
 count=0;maxdepth=0
 def split(i,a,b,k):
  nonlocal count,maxdepth
  if test(i,a,b):
   maxdepth=max(maxdepth,k)
   count+=1
   return
  if k>22:raise ValueError('failure',g,i,float(a),float(b))
  c=(a+b)/2
  split(i,a,c,k+1);split(i,c,b,k+1)
 for i in (0,1):split(i,F(0),B,0)
 print('PASS stationary comparison at curvatures',g,h,'subintervals',count,'depth',maxdepth, flush=True)
if __name__=='__main__':
 for g in (2,3,4):
  verify(g,rates[g+1][0]);verify(g+1,rates[g][1])
  check(g)
