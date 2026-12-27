"""Rational comparison over every stationary gross return in original benchmark."""
from bounds import Q, rates, load, interp
from fractions import Fraction as F
if not __debug__:raise RuntimeError('enable assertions')
def check(g):
 r,u=rates[g]
 R=F(r,100000);U=F(u,100000)
 A,*L=load(g,r);J,*H=load(g,u)
 B=F(A[-1],Q);assert A[-1]==J[-1]
 beta=F('.96');floor=F('.979')
 m=1+3*(U-R)
 wage=[F('.8'),F('1.2')]
 # Demand m(t)/(t-.92) strictly decreases. R=U policies preserve [0,B] in this scale
 assert 3*(R-F('.92'))<1 and 1+3*(floor-R)>0
 def cons(i,x):
  def c(u):
   return [interp(A,L[i+2],-(-Q*x//1) if u else Q*x//1,u)/F(Q),
    m*interp(J,H[i],-(-Q*x//m) if u else Q*x//m,u)/F(Q)-(U-R)*(x+3*wage[i])]
  return min(c(False)),max(c(True))
 for i in (0,1):
  c,C=cons(i,B)
  assert R*B+wage[i]-c < B-F(".003")
 def root(x):
  assert 0<x<=1
  lo=0;hi=Q+1
  while lo+1<hi:
   t=(lo+hi)//2
   if t**g*x.denominator<=Q**g*x.numerator:lo=t
   else:hi=t
  return F(lo,Q)
 gr=root(beta*R)
 def test(i,a,b):
  p=F(9-8*i,10)
  y=wage[i];y3=3*y
  c0,C0=cons(i,a);c1,C1=cons(i,b)
  c=c0
  C=C1+(U-R)*(b+y3)
  delta=U-floor
  if a+y3>F('2.4'):delta=min(delta,max(F(0),C-wage[0])/(a+y3-3*wage[0]))
  # s bounds at the target states. Saving increases in wealth.
  s=max(F(0),R*a+y-C0);t=min(B,R*b+y-c1)
  if t<s:raise ValueError('invalid bracket')
  x=[]
  for l in (0,1):
   v,V=cons(l,s)[0],cons(l,t)[1]
   x.append((v,V+(U-R)*(t+3*wage[l])))
  gl=root(beta*max(floor,R-delta))
  M=c-y*m-(U-gr)*b+gl*y3+(c-delta*b)*beta/g
  if M<=0 or c<=delta*b:return False
  for d in (0,delta):
   z=[(v-d*(t+3*ell),V-d*(s+3*ell)) for (v,V),ell in zip(x,wage)]
   if min(y[0] for y in z)<=0:return False
   for f in [z[1][0]/z[0][1],z[1][1]/z[0][0]]:
    lhs=p*f**(g+1)*(t+3*wage[0])+(1-p)*(t+3*wage[1])
    if lhs**g>=(M+t)**g*(p*f**g+1-p)**(g+1):return False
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
 print('PASS stationary comparison at curvature',g,'subintervals',count,'depth',maxdepth, flush=True)
if __name__=='__main__':
 for g in (2,3,4,5):check(g)
