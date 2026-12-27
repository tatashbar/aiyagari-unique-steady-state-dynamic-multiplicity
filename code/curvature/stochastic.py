"""Standalone exact certificate for the fixed 240-label economy."""
from fractions import Fraction as Q
if not __debug__:raise RuntimeError("Enable assertions")
D=10**12
def ceil(a,b):return -((-a)//b)
def I(v):
 v=Q(v)*D
 return v.numerator//v.denominator, ceil(v.numerator,v.denominator)
def box(l,h):return I(l)[0],I(h)[1]
def add(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def mul(x,y):
 v=[a*b for a in x for b in y];return min(v)//D,ceil(max(v),D)
def div(x,y):
 assert y[0]>0
 return mul(x,(D*D//y[1],ceil(D*D,y[0])))
def power(x,k):
 z=one
 for _ in range(k):z=mul(z,x)
 return z
def sumI(xs):
 z=zero
 for x in xs:z=add(z,x)
 return z
zero=I(0);one=I(1);d=I('.88');beta=I('.94');q=I(Q(1,3))
r0=Q('1.05');g0=Q('.99565');K=Q(1,3)/(r0-Q('.88'));N=159
B=[];G=[]
for j in range(3):
 T=32+3*j;n=48+5*j
 def profile(t):
  x=Q(t,T)
  return x*(1+Q('.34')*(1-x)) if t<=T else min(Q(1),Q(n-t,10))
 B.append([(1+Q(j,1000))*profile(t) for t in range(n+1)])
 G.append([g0**t for t in range(n)])
assert sum(map(len,G))==N
bscale=K*N/sum(map(sum,B));cscale=(1+(r0-1)*K)*N/sum(map(sum,G))
lab=[[cscale*u+bscale*(b-r0*a) for u,a,b in zip(g,h,h[1:])] for g,h in zip(G,B)]
assert sum(map(sum,lab))==N and min(map(min,lab))>Q('.51') and max(map(max,lab))<Q('1.37')
assert len(set(sum(lab,[])))==N
p=Q(".94")
PV=[sum(x*p**j for j,x in enumerate(row))/(1-p**len(row)) for row in lab]
assert len(set(PV))==3
labels=[[I(x) for x in ll] for ll in lab]
from math import comb
P=10
C=[[Q(comb(h,j))/r0**h for h in range(1,27)] for j in range(P)]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
V=[[dot(a,b) for b in C]+[Q(-int(i==0))] for i,a in enumerate(C)]
for i in range(P):
 V[i]=[a/V[i][i] for a in V[i]]
 for j in range(P):
  if i!=j:V[j]=[a-V[j][i]*b for a,b in zip(V[j],V[i])]
coefs=[Q(1)]+[dot(col,[row[-1] for row in V]) for col in zip(*C)]
sigma=[Q('.025')*x/max(map(abs,coefs)) for x in coefs]
assert sigma[0]>Q('.004')
errbound=sum(abs(sum(Q(comb(h,j))*sigma[h]/r0**h for h in range(j,27)))/100**j for j in range(27))
assert errbound<Q('5e-20')
sigma[0]+=Q('6e-20')
assert abs(sigma[2])==Q('.025') and (gmin_temp:=Q('.99559')/Q('1.06'))**31*(1+gmin_temp)>Q('.2')
shock=[[Q(0)]*(len(L)-27)+sigma for L in lab]
expanded=[[l+s*u for l,u in zip(L,U)] for L,U in zip(lab,shock) for s in [-1,1]]
assert len(set(sum(expanded,[])))==240
assert min(map(min,expanded))>Q('.49') and max(map(max,expanded))<Q('1.5')
def spell(L,r,g):
 residual=den=zero
 z=one;u=one;path=[]
 for l in L:
  path.append(u)
  residual=add(residual,mul(sub(l,u),z))
  den=add(den,mul(u,z))
  u=mul(u,g);z=div(z,r)
 c0=add(one,div(residual,den))
 c=[mul(t,c0) for t in path]
 b=[zero]*(len(L)+1)
 for j in range(len(L)-1,0,-1):
  b[j]=div(add(b[j+1],sub(c[j],L[j])),r)
 return b,c
def gap(r,g):
 a=sumI(sumI(spell(L,r,g)[0]) for L in labels)
 return sub(mul(sub(r,d),a),mul(I(N),q))
rmin=Q('1.04');rmax=Q('1.06');gmin=Q('.99559');gmax=Q('.99572')
assert Q('.94')*rmin<gmin**5 and Q('.94')*rmax>gmax
X=box(rmin,rmax);growth=box(gmin,gmax)
Y=[];birth=[];end=[]
for t0 in range(40):
 X=box(rmin+Q(t0,2000),rmin+Q(t0+1,2000))
 for L,U in zip(labels,shock):
  b0,c0=spell(L,X,growth)
  for sign in [-1,1]:
   sh=[I(sign*v) for v in U]
   b=b0[:];err=(-1,1);dev=zero
   for j in range(len(L)-1,0,-1):
    if j>len(L)-27:dev=div(sub(dev,sh[j]),X)
    else:dev=zero
    b[j]=add(add(b[j],dev),err)
   c=[add(x,err) for x in c0]
   birth.append(c[0][0]);end.append(c[-1][1])
   for t,l in enumerate(L):
    l=add(l,sh[t])
    if t:assert b[t][0]>0
    assert b[t][1]<5*D and c[t][0]>6*D//10 and c[t][1]<16*D//10
    assert c[t][0]-15*b[t][1]//100>D//20
    diff=add(mul(sub(X,one),b[t]),sub(l,c[t]))
    excess=sub(mul(beta,c[t]),add(mul(I('.15'),b[t]),mul(I(5), (max(diff[0],0),max(diff[1],0)))))
    assert excess[0]>D//10000, (t,excess)
    Y.append((b[t],c[t],l))
def hull(A):return min(a[0] for a in A),max(a[1] for a in A)
Y=[tuple(hull(x) for x in zip(*Y[i::(2*N)])) for i in range(2*N)]
X=box(rmin,rmax)
assert min(birth)>max(end)
print('positive assets, reset and stationary inequalities')
for j in range(400):
 r=box(rmin+Q(j,20000),rmin+Q(j+1,20000))
 assert gap(r,I(gmin))[1]<-100,(j,gap(r,I(gmin)))
 assert gap(r,I(gmax))[0]>100,(j,gap(r,I(gmax)))
print('clearing faces')
Rl=(Q(1,3)+Q('.88')*Q('.51'))/(Q(1,3)+Q('.51'))
assert 1/(Q('.94')*Rl)-1<Q('.15')
assert Q('.95')**3 < (rmin-Q('.88'))/(1/Q('.94')-Q('.88'))
assert Q('1.82')**3>(rmax-Q('.88'))/(Q('.25')*Q('.12'))
def ratio(w):
 den=add(one,add(w,mul(w,w)));w3=power(w,3)
 t=div(den,w3);den=mul(t,add(den,w3))
 total=zero
 for b,c,l in Y:
  z=sub(l,mul(mul(t,sub(X,d)),b))
  m=add(one,div(mul(mul(I(Q(4,3)),sub(w,one)),z),c))
  assert m[0]>0
  p=power((min(m[0],D),min(m[1],D)),6)
  total=add(total,div(mul(z,z),mul(c,p)))
 return div(mul(I(Q(5,2*N)),total),den)[1]
worst=max(ratio(box(Q(i,200),Q(i+1,200))) for i in range(190,364))
print('worst normalized loss upper numerator',worst,'over',D)
assert worst<700*D//1000
def log(x):
 z=div(sub(x,one),add(x,one));a=z;s=zero
 assert max(map(abs,z))<=35*D//100
 for j in range(20):
  s=add(s,div(a,I(2*j+1)))
  a=mul(a,mul(z,z))
 return add(mul(I(2),s),(-1,1))
logs=[[log(I(x)) for x in L] for L in expanded]
raw=sum(logs,[])
mean=div(sumI(raw),I(2*N))
var=sub(div(sumI(mul(x,x) for x in raw),I(2*N)),mul(mean,mean))
pair=sumI(mul(a,b) for ll in logs for a,b in zip(ll,ll[1:]))
pair=add(pair,div(mul(sumI(ll[-1] for ll in logs),sumI(ll[0] for ll in logs)),I(6)))
rho=div(sub(div(pair,I(2*N)),mul(mean,mean)),var)
print('log variance and correlation, denominator',D,var,rho)
assert I(Q('.27')**2)[1]<var[0]<var[1]<I(Q('.272')**2)[0]
assert I('.890')[1]<rho[0]<rho[1]<I('.900')[0]
print('PASS: fixed primitive exclusion for all gamma in [1,5]')
