"""Local exclusion, directed integer arithmetic. Uses endpoint and tail witnesses."""
from energy import I,N,one,two,four,num,interp,load
from bounds import rates
from functools import lru_cache
if not __debug__:raise RuntimeError('enable assertions')
def powi(x,j):
 assert x.l>0 and j>=1
 v=x
 for _ in range(j-1):v=v*x
 return v
def root(x,j):
 assert x.l>0
 def at(v):
  a=v*N**(j-1);b=1<<((a.bit_length()+j-1)//j)
  while True:
   t=((j-1)*b+a//(b**(j-1)))//j
   if t>=b:break
   b=t
  assert b**j<=a<(b+1)**j
  return b
 return I(at(x.l),at(x.h)+1)
def units(g):
 l,r=rates[g]
 L=load(g,l);R=load(g,r)
 B=L[0][-1]
 assert R[0][-1]==B
 l=l*(N//100000);r=r*(N//100000)
 T=I(l,r);m=N+3*(r-l)
 @lru_cache(None)
 def delta(i,x):
  a=min(B,-(-x*m//N))
  y=num(800+400*i)
  lower=(I(l-N)*I(a)+y-I(interp(L[0],L[i+3],a,True))).l
  b=x*N//m
  upper=(I(m)*(I(r-N)*I(b)+y-I(interp(R[0],R[i+1],b)))).h
  return I(lower,upper)/I(N,m)
 def state(i,b):
  u=delta(i,b.l);v=delta(i,b.h)
  ds=I(v.l,u.h)
  a=b+ds
  s=I(max(0,a.l),min(B,a.h))
  y=num(800+400*i)
  c=I(((T-one)*I(b.l)+y-u).l,((T-one)*I(b.h)+y-v).h)
  return c,ds,s
 return B,T,state
def run(g,db=10):
 B,R,state=units(g)
 G=root(num(960)*R,g);e=num(640)*(R-num(920));S=I(N*9//16)/(R-num(920))
 n,k,tau,h,m,tilt={3:(4,1641,104200,99266,3404,103630),4:(7,1525,94310,98885,2028,98280),5:(10,1435,83590,98660,1418,94830)}[g]
 k,tau,h,m,tilt=[I(x*(N//100000)) for x in (k,tau,h,m,tilt)]
 grid=list(range(0,30*N,db*N//1000))+list(range(30*N,B,db*N//250))+[B]
 costs=[[],[]]
 for i in (0,1):
  p=num(900-800*i);ell=num(800+400*i)
  for x,y in zip(grid,grid[1:]):
   b=I(x,y)
   c,ds,s=state(i,b)
   ll=state(1,s)[0]/state(0,s)[0]
   f=I(max(ll.l,min(tilt.l,ll.h)))
   w=one-p+p*powi(f,g)
   P=(p*powi(f,g+1)+(one-p)*tilt)/(w*root(w,g))
   H=powi(one+m*b,n)
   U=powi(one+m*ds/(one+m*b),n)
   K=k*U*P
   M=num(360)*ell-e*b
   A=U+K
   D=-(U+two*K)*M
   F=K*M.sq()
   B0=R*(h-U-two*K)
   C=K*R.sq()-k*h*R*G*(tilt if i else one)
   E=two*K*R*M+h*e*c*(one-tau*powi(c,g)/H)/num(1000*g)
   if i==0 and y<=N//100:
    lo=state(0,I(0))[0];hi=state(1,I(0))[0]
    assert (num(960)*R*powi(c,g)*(p/powi(lo,g)+(one-p)/powi(hi,g))).h<N
    C2=C+A*R.sq()+B0*R;E2=E+R*(D+two*A*M)+B0*M;F2=F+M*(D+A*M)
   else:
    C2=C-B0.sq()/(four*A);E2=E-B0*D/(two*A);F2=F-D.sq()/(four*A)
   assert C2.l>0,(g,i,x/N,C2.l/N)
   value=(E2.sq()/(four*C2)-F2)*H*num(1000*g)/(powi(c,g+1)*h*e*tau*S)
   costs[i].append(max(0,value.h))
 print('maxima',g,[max(y)/N for y in costs],flush=True)
 from law import majorize
 upper=majorize(g,grid,costs)/N
 print('local cost',g,upper,float(upper),flush=True)
 assert upper<1
if __name__=='__main__':
 for g in (5,4,3):run(g)
