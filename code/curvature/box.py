"""Rational bounds for the existence theorem over every scalar tuple."""
from fractions import Fraction as Q
from math import comb
from itertools import product
if not __debug__:raise RuntimeError("Enable assertions")
def price(lo,hi,j=0):
 b,d,q=lo;B,D,T=hi
 u=b*(q+Q('.37')*d)/(q+Q('.37'))
 s=T/(1/B-D)
 c=1+q*(1/B-1)/(1/B-d)
 if b*c-(s+Q('.9'))*(1-u*u)/(2*u)>Q('.64'):return 1
 assert j<40
 k=j%3
 mid=(lo[k]+hi[k])/2
 return price(lo,hi[:k]+(mid,)+hi[k+1:],j+1)+price(lo[:k]+(mid,)+lo[k+1:],hi,j+1)
print("Stationary comparison boxes",price((Q('.94'),Q('.88'),Q(1,3)),(Q('.99'),Q('.96'),Q(2,3))))
def co(p,l):
 n=len(p)-1
 return [sum(p[j]*comb(j,k)*l**(j-k) for j in range(k,n+1)) for k in range(n+1)]
for p in [[810,4860,7605,2850,-3493,-3612,-519,720,369,54],[90,-30,-185,5,203,133,26]]:
 assert min(co(p,5))>0
 n=len(p)-1
 for j in range(100):
  c=co(p,Q(j,20))
  assert all(sum(c[i]*comb(k,i)/Q(comb(n,i)*20**i) for i in range(k+1))>0 for k in range(n+1))
x=Q('1.50')/Q('.63')
assert (Q('.63')+1/x)**5*x**2>(Q('.63')+1-Q('.15'))**5
assert Q('.722')**2>Q('.52') and Q('.633')**2>Q('.4')
assert Q(5,4)*(Q('.36')+(Q('.722')*Q('.18')+Q('.633')*Q('.55')*Q('.552'))**2/Q('.85')**6)<Q('.8')
assert 3*(1/Q('.94')-Q('.88'))<Q('.552')
assert (Q(2,3)/(1/Q('.99')-Q('.96'))+Q('.9'))/300<Q('.05')
print('PASS: polynomial bounds and normalized cost below .8')
# Edge process. Each site has two signs. Rows of transition numerators sum to 200.
z=-880
states=[]
for jump in [110]*16+[-40]+[-280]*6+[-40]:
 states.extend([z-8,z+8])
 z+=jump
assert z==-880 and len(states)==48 and sum(states)==0
assert max(map(abs,states))<=888 and sum(t*t for t in states)<48*550**2
edges=[(i,((i//2+j)%24)*2+k,p) for i in range(48) for j,p in enumerate([3,97]) for k in range(2)]
assert max(states[j]-states[i] for i,j,p in edges)<=126
R0=1/Q('.99');R1=1/Q('.94')
D=10**12
def lab(i,j,r):return 1+Q(states[j],1000)-r*Q(states[i],1000)
for r in (R0,R1):
 assert sum(p*(lab(i,j,r)-1)**2 for i,j,p in edges)<48*200*Q('.18')**2
 assert all(Q('.64')<lab(i,j,r)<Q('1.19') for i,j,p in edges)
def logcenter(x):
 v=(x-1)/(x+1)
 assert abs(v)<Q('.23')
 return (2*sum(v**k/k for k in range(1,18,2))*D)//1
assert 2*Q('.23')**19/(19*(1-Q('.23')**2))<Q('1e-12')
# Log error away from midpoint plus truncation and rounding.
assert (R1-R0)/128*Q('.888')/Q('.64')+Q('2e-12')<Q('.00059')
for t in range(64):
 r=R0+(R1-R0)*Q(2*t+1,128)
 u=[0]*48
 data=[]
 for i,j,p in edges:
  v=logcenter(lab(i,j,r))
  u[i]+=p*v
  data.append((v,j,p))
 avg=Q(sum(u),48*200*D)
 var=Q(sum(v*v*p for v,j,p in data),48*200*D**2)-avg**2
 cov=Q(sum(v*p*u[j] for v,j,p in data),48*200**2*D**2)-avg**2
 assert Q('.182')**2<var<Q('.194')**2
 eps=Q('.00059')
 err=eps*(Q('.388')+eps)
 assert Q('.82')*(var+err)<cov-err and cov+err<Q('.87')*(var-err)
print('PASS: limiting log SD in (.18,.20), persistence in (.82,.87)')
