"""Truncated wealth bounds, integer arithmetic. Run with Python 3 and assertions."""
from functools import lru_cache
from bisect import bisect_left
assert __debug__
Q=10**9
Bnum,Bden=675,146
A=list(range(0,4*Q,Q//20))+list(range(4*Q,20*Q,Q//4))+list(range(20*Q,30*Q+1,Q//2))
H=14*Q; sigma=198*Q//100
def ir(n,d):
 t=int(n**(1/d))
 while t**d>n:t-=1
 while (t+1)**d<=n:t+=1
 return t
@lru_cache(None)
def prices(x):
 w=ir(x**9*Q**16,25)
 lo=92*Q//100+73*w*Q//(600*x)
 hi=92*Q//100+73*(w+1)*Q//(600*x)+1
 return w,lo,hi,92*x//100+73*(w+1)//216+2
@lru_cache(None)
def gup(g,x):
 return ir(24*prices(x)[2]*Q**(g-1)//25,g)+1
def threshold(Y,g):
 return [[a+ir(10*(v*u)**g//(9*u**g+v**g),g) for a,v,u in zip(A,Y[i],Y[1-i])] for i in range(2)]
def at(T,m):
 j=bisect_left(T,m)
 if not j:return m
 if j>=len(A):return T[-1]-A[-1]
 return m-A[j]+(A[j]-A[j-1])*(T[j]-m)//(T[j]-T[j-1])
def solve(g,caps,h):
 Z0=caps[0]*Q//100
 T=lambda x: Q+h*(x-Q)//1000
 # Normalize by g(current). A uniform seed is .8+.02 min(a,30).
 for x in range(Q,Z0,Q//1000):
  y=x+Q//1000
  assert (40*Q+30*prices(y)[1]+4*prices(x)[0]//5)*50 >= 70*51*gup(g,x)
 seed=[[8*Q//10+a//50 for a in A]]*2
 # Minimum cash is at the clamped point a/(B ell).
 z=[[5*a*Bden//(i*Bnum) for a in A] for i in (4,6)]
 W=[[prices(max(Q,t))[0] for t in row] for row in z]
 def step(S,v,Z,n):
  assert all(all(a<b for a,b in zip(row,row[1:])) for row in S)
  Y=[[100*Q]*len(A) for i in range(2)]
  x=v
  for j in range(1,n+1):
   y=v+(Z-v)*j//n
   w,r=prices(x)[:2];u,k=prices(y)[:2];G=gup(g,x)
   for i,e in enumerate([4,6]):
    s=S[i];L=Y[i];M=e*w//5;N=e*u//5
    for l,(a,t,p) in enumerate(zip(A,z[i],W[i])):
     if t<x:m=M+r*a//Q
     elif t>=y:m=N+k*a//Q
     else:m=92*a//100+e*5*p//16
     c=at(s,m)*Q//G
     if c>L[l]:continue
     L[l]=c
   x=y
  return threshold(Y,g)
 def future(v,Z,n):
  seq=[v]
  for _ in range(150):seq.append(T(seq[-1]))
  S=threshold(seed,g)
  for x in seq[-2::-1]:S=step(S,x,Z,n)
  return S
 # High stocks force savings at H down. Low stocks bound total assets instead.
 S=future(T(18*Q//10),Z0,16)
 assert prices(1926*Q//1000)[1]<Q and prices(1926*Q//1000)[2]<Q
 assert prices(18*Q//10)[3]-8*Q*Bden//(10*Bnum)<sigma
 w=prices(18*Q//10)[0]
 c=sum(at(row,e*w//5) for row,e in zip(S,[4,6]))
 assert prices(1926*Q//1000)[3]-c*Bden//(2*Bnum)<sigma
 S=future(T(1926*Q//1000),Z0,16)
 for i,e in enumerate([4,6]):
  for x in [1926*Q//1000,Z0]:
   w,_,r,_=prices(x)
   assert S[i][A.index(H)]>=e*(w+1)//5+r*H//Q+2,(g,i,x,S[i][A.index(H)]-H)
 print('Tail verified',g,flush=True)
 for u0,v0 in zip(caps,caps[1:]):
  Z=u0*Q//100;z0=v0*Q//100
  n=4 if u0>236 else 9
  S=future(z0,Z,n)
  rZ=prices(Z)[1];p=max(0,Q-(gup(g,Z)*Q//rZ+1))
  for j in range(1,160):
   def gap(v):
    w,r,_,F=prices(v)
    M=[e*w//5 for e in [4,6]]
    L=[at(t,m) for t,m in zip(S,M)]
    k=min((at(t,m+r*H//Q)-l)*Q//H for t,m,l in zip(S,M,L))
    assert 0<=k<=Q//2
    floor=p*r//Q
    lift=floor*v+max(0,k-floor)*max(0,v-sigma)
    return 2*Bnum*((F-z0)*Q-lift)-Bden*sum(L)*Q
   if gap(Z)<0:break
   a=113*Q//100;b=Z
   assert gap(a)<0,(g,u0,v0,j,z0)
   for _ in range(19):
    v=(a+b)//2
    if gap(v)<0:a=v
    else:b=v
   assert a>113*Q//100 and gap(a)<0
   S=step(S,a,Z,n);z0=a
  else:raise AssertionError
  print('Cap',g,u0,v0,j,flush=True)
 assert prices(caps[-1]*Q//100)[1]**(g-1)*25>24*Q**(g-1)
if __name__=='__main__':
 solve(5,[286,236,234,233,232],941)
 solve(4,[271,232,225,219,216,214],935)
