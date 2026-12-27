"""Independent rational checker of the three-spell comparison.
The labor labels are uniformly weighted. All acceptance checks use exact fractions
and outward rounding at consumption and cost bounds. It operates over
all real CRRA coefficients from 2 to 5 and all feasible capital levels.
"""
from fractions import Fraction as F
from math import floor,ceil,gcd
from itertools import product
if not __debug__:raise RuntimeError
beta=F('.94'); d=F('.88');alpha=F('.25');R=F('1.045')
Q=alpha/(1-alpha)
S=Q/(R-d)
C=1+(R-1)*S
def growth(p,D=10**10):
 a,b=0,D
 target=(beta*R)**p.denominator*D**p.numerator
 while a+1<b:
  m=(a+b)//2
  if m**p.numerator<=target:a=m
  else:b=m
 assert a**p.numerator<=target<b**p.numerator
 return F(a,D), F(b,D)
def moments(assets,data):
 # At a fixed g, each combination occurs with equal mass.
 # The two signs evolve by left shift and a fresh fair sign.
 # Log earnings have slope in log g bounded by 61 c/ell.
 assert all(y<F("2.2")*(x+a-R*b) and F('.43')<x+a-R*b and y+a-R*b<F('1.65') for Z in data for b,a,x,y in Z)
 m=10**12
 n=len(assets)
 assert n==684 and max(t for t,*_ in assets)==61
 G,H=growth(F(2))[0],growth(F(5))[1]
 steps=448
 assert 135*(H-G)/(2*steps*G)<F('.00099')
 A=[floor((a-R*b)*m) for t,b,a in assets]
 first=[i for i,(t,*_) in enumerate(assets) if t==0]
 assert len(first)==12
 # Verify the log enclosure with z=(y-1)/(y+1).
 # All log inputs remain in [.42,1.66], hence |z|<.41.
 assert F('.58')/F('1.42')<F('.41')
 assert 2*F('.41')**25/(25*(1-F('.41')**2))<F('1e-9')
 def lg(y):
  assert 42*m<=100*y<=166*m
  v=(y-m)*m//(y+m)
  z=v*v//m
  p=v
  s=0
  for k in range(1,24,2):
   s+=p//k
   p=p*z//m
  return 2*s
 for j in range(steps):
  g=G+(H-G)*F(2*j+1,2*steps)
  q=[g.numerator**i*g.denominator**(61-i) for i in range(62)]
  Z=sum(q[t] for t,b,a in assets)
  c=[(m*n*C.numerator*x)//(Z*C.denominator) for x in q]
  V=[lg(c[t]+u) for (t,*_),u in zip(assets,A)]
  sv=sum(V);v2=n*sum(x*x for x in V)-sv*sv
  assert (211*m*n)**2<10**6*v2<(329*m*n)**2
  f=sum(V[i] for i in first)
  cov=0
  for i,x in enumerate(V):
   if i//4+1==n//4 or assets[(i//4+1)*4][0]==0:
    cov+=x*f
   else:
    t=(i//4+1)*4+2*(i%2)
    cov+=6*x*(V[t]+V[t+1])
  cross=n*cov-12*sv*sv
  assert 900*12*v2<1000*cross<920*12*v2
 print('PASS: .21 < SD(log earnings) < .33, .89 < lag-one correlation < .93')
def verify():
 t1,t2,t3,h,steps=30,7,15,F(".015"),6
 labels=[]
 for j in range(3):
  T=t1+3*j
  N=T+t2+t3+2*j
  def b(t):
   if t<=T:
    s=F(t,T);return s*(1+F('.34')*(1-s))
   if t<=N-t3:return F(1)
   return F(N-t,t3)
  for t,i,k in product(range(N),(-1,1),(-1,1)):
   labels.append((t,b(t),b(t+1),h*i*(t>0),h*k*(t<N-1)))
 assert gcd(t1+t2+t3,5)==1
 n=len(labels)
 scale=S*n/sum(r[1] for r in labels)
 assets=[(t,scale*b+e,scale*a+f) for t,b,a,e,f in labels]
 assert all(b>=0 and a>=0 for t,b,a in assets)
 assert sum(row[1] for row in assets)==sum(row[2] for row in assets)==n*S
 data=[]
 for i in range(steps):
  g1,g2=(2+F(3*k,steps) for k in [i,i+1])
  low=growth(g1)[0]
  high=growth(g2)[1]
  L=sum(low**t for t,*_ in assets)
  U=sum(high**t for t,*_ in assets)
  def c(t):
   x=F(floor(C*n*low**t/U*10**7),10**7)
   y=F(ceil(C*n*high**t/L*10**7),10**7)
   return x,y
  cc={t:c(t) for t,*_ in assets}
  Z=[(b,a,*cc[t]) for t,b,a in assets]
  minimum=min(x+a-R*b for b,a,x,y in Z)
  assert minimum>0
  rl=(Q+d*(1-minimum))/(Q+1-minimum)
  lam=beta*rl
  gmin=1-(1-lam)*(1+lam)/(2*lam*g1)
  # exp(y)>=1+y and -log(lam)<= (1/lam-lam)/2 for 0<lam<=1
  margin=min(gmin*b+beta*x/g2-a for b,a,x,y in Z if a>0)
  print('curvature',float(g1),float(g2),'minimum',float(minimum),'saving gap',float(margin),flush=True)
  assert margin>F(".005")
  data.append(Z)
 moments(assets,data)
 # combine all curvature bounds for the loss estimate
 Y=[(b,a,min(Z[i][2] for Z in data),max(Z[i][3] for Z in data)) for i,(t,b,a) in enumerate(assets)]
 assert (R-d)/(1/beta-d)>F('.96')**3 and (R-d)/(alpha*(1-d))<F('1.8')**3
 def A(t):return (1+t+t*t)/t**3
 worst=0
 for j in range(24,45):
  z,w=F(j,25),F(j+1,25)
  q1,q2=A(w),A(z)
  cost=0
  for b,a,x,y in Y:
   l=x+a-R*b-(R-d)*q2*b
   u=y+a-R*b-(R-d)*q1*b
   m=1+min(0,(z-1)*l,(z-1)*u,(w-1)*l,(w-1)*u)/x
   assert m>0
   cost+=ceil(max(l*l,u*u)/(x*m**6)*10**8)
  charge=F(5,4)*cost/(10**8*n*Q*q1*(1+z+z*z+z**3))
  worst=max(worst,charge)
 print('maximum charge',float(worst))
 assert worst<F(".224")
 print('PASS: independent high-curvature design bounds')
if __name__=='__main__':verify()
