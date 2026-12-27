"""Independent integer replay of the tail-based capital caps and scalar constants.
Uses a different asset grid, stock partition, precision and forecast depth.
No imports from the main verification code."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from bisect import bisect_right
if not __debug__:raise RuntimeError("enable assertions")
Q=10**10
A=list(range(0,5*Q,Q//25))+list(range(5*Q,20*Q,Q//5))+list(range(20*Q,30*Q+1,2*Q//5))
assert A[-1]==30*Q
H=14*Q
sigma=198*Q//100
assert H in A
def fifth(n):
 a=1<<((n.bit_length()+4)//5)
 while True:
  b=(4*a+n//a**4)//5
  if b>=a:break
  a=b
 assert a**5<=n<(a+1)**5
 return a
def root(n,g):
 if g==5:return fifth(n)
 assert g==4
 return isqrt(isqrt(n))
@lru_cache(None)
def wage(x):return fifth(fifth(x**9*Q**16))
def lowR(x):return 92*Q//100+73*Q*wage(x)//(600*x)
def hiR(x):return 92*Q//100+1+73*Q*(wage(x)+1)//(600*x)
def resources(x):return (552*x+73*(wage(x)+1)*25//9+601)//600
def grow(x,g):return root(24*Q**(g-1)*hiR(x)//25,g)+1
def lower(threshold,m):
 k=bisect_right(threshold,m)
 if not k:return m
 if k==len(A):return threshold[-1]-A[-1]
 # Linear interpolation in threshold, computed from the left knot.
 a,b=threshold[k-1],threshold[k]
 return a-A[k-1]+(m-a)*(b-a-A[k]+A[k-1])//(b-a)
def euler(rows,g):
 out=[]
 for i in range(2):
  row=[a+root(10*x**g*y**g//(x**g+9*y**g),g) for a,x,y in zip(A,rows[i],rows[1-i])]
  assert all(0<x<y for x,y in zip(row,row[1:]))
  out.append(row)
 return out
point=[[5*146*a//(675*e) for a in A] for e in [4,6]]
atmin=[[92*a//100+5*e*wage(max(x,Q))//16 for x,a in zip(row,A)] for e,row in zip([4,6],point)]
def check(g,caps,h):
 forecast=lambda x:Q+h*(x-Q)//1000
 for l in range(Q,caps[0]*Q//100,Q//2000):
  assert 5*(40*Q+30*lowR(l+Q//2000))+4*wage(l)>=357*grow(l,g)
 base=euler([[4*Q//5+a//50 for a in A]]*2,g)
 def prepend(S,v,Z,n):
  C=[[10**20]*len(A) for _ in range(2)]
  for j in range(n):
   x=v+(Z-v)*j//n;y=v+(Z-v)*(j+1)//n
   left,right=lowR(x),lowR(y)
   scale=grow(x,g)
   for e,row,critical,optimal,prior in zip([4,6],C,point,atmin,S):
    l=wage(x)*e//5;r=wage(y)*e//5
    for k,a in enumerate(A):
     t=critical[k]
     m=l+left*a//Q if t<x else r+right*a//Q if t>=y else optimal[k]
     val=lower(prior,m)*Q//scale
     if val<row[k]:row[k]=val
  return euler(C,g)
 def future(start,Z,n):
  stocks=[start]
  for _ in range(159):stocks.append(forecast(stocks[-1]))
  S=base
  for x in reversed(stocks):S=prepend(S,x,Z,n)
  return S
 Z=caps[0]*Q//100
 x,y=18*Q//10,1926*Q//1000
 assert (resources(x)-sigma)*675<146*4*Q//5 and hiR(y)<=Q
 S=future(forecast(x),Z,17)
 assert (resources(y)-sigma)*675<73*sum(lower(row,wage(x)*e//5) for row,e in zip(S,[4,6]))
 S=future(forecast(y),Z,17)
 for z in (y,Z):
  for e,row in zip([4,6],S):
   assert row[A.index(H)]*5*Q>=e*(wage(z)+1)*Q+5*hiR(z)*H
 for u,v in zip(caps,caps[1:]):
  z=v*Q//100;Z=u*Q//100
  n=6 if u>236 else 10
  S=future(z,Z,n)
  p=max(0,Q-1-grow(Z,g)*Q//lowR(Z))
  for step in range(1,201):
   def rejects(x):
    r=lowR(x);slope=p*r//Q
    costs=[lower(t,wage(x)*e//5) for e,t in zip((4,6),S)]
    gains=[lower(t,wage(x)*e//5+r*H//Q)-l for e,t,l in zip((4,6),S,costs)]
    chord=min(gains)*Q//H
    assert 0<=chord<=Q//2 and 0<=slope<=Q//2
    rhs=(resources(x)-z)*Q-slope*x-max(chord-slope,0)*max(x-sigma,0)
    return 675*rhs<73*sum(costs)*Q
   if rejects(Z):break
   a=113*Q//100;b=Z
   for _ in range(23):
    m=(a+b)//2
    if rejects(m):a=m
    else:b=m
   assert 100*a>113*Q and rejects(a)
   S=prepend(S,a,Z,n)
   z=a
  else:raise AssertionError
  print('verified',g,u,v,step,flush=True)
 assert lowR(caps[-1]*Q//100)**(g-1)*25>24*Q**(g-1)
def constants4():
 # The first low-state correction when v < 0.
 assert F('.64')*F('.11555')*100/100<F('.085')
 assert (F('.64')*F('.11555'))**25<F('.085')**25*F('.922')**41
 assert (1+F('.022')*F('.001'))**5/F('.8')**4-F('.784')<F('1.7')
 assert F(1)/(F('.8')+F('.001')/F('.96'))**4>F('.784')
 assert F('.085')*F('.078')*F('1.7')<F('.012')<F('.09')*F('.53')
 # For t in [0,1], bound (1-t) times the cubic in t in Bernstein form.
 a=F('1.7')
 u=[1,3*a/4,a*a/2,a**3/4]
 f=[1]+[u[i]-u[i-1] for i in range(1,4)]+[-u[-1]]
 from math import comb
 b=[sum(F(comb(k,i),comb(4,i))*f[i] for i in range(k+1)) for k in range(5)]
 assert max(b)<F('1.3')
 print('verified correction and slack bound',max(b),flush=True)
if __name__=='__main__':
 constants4()
 check(4,[271,232,225,219,216,214],935)
 check(5,[286,236,234,233,232],941)
