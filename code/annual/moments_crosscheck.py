"""Independent continuous-domain check for the two-state log benchmark.
Run python moments_crosscheck.py DIRECTORY where DIRECTORY contains the
two return tables and four witness tables. No other files are imported.
Without an argument, the checker looks beside itself.
"""
from bisect import bisect_left as left,bisect_right as right
from fractions import Fraction as F
from pathlib import Path
import sys
if not __debug__: raise RuntimeError
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
D=10**14
H=10**10
rr=(104044,104049)
def read(r):
 rows=[]
 for line in (root/('R%d.txt'%r)).read_text().splitlines():
  row=line.split();assert len(row)==5
  assert all(z.count('.')==1 and len(z.split('.')[1])==14 for z in row)
  rows.append([int(z.replace('.','')) for z in row])
 a=list(zip(*rows))
 assert len(a)==5 and a[0][0]==0 and a[0][-1]==400*D and all(x%10**5==0 for x in a[0])
 for i in range(2):
  assert all(0<l<=u for l,u in zip(a[i+1],a[i+3]))
 return a
def y(i):return (4+2*i)*D//5
def gp(i,x,b,c):return rr[b]*(x//100000)+y(i)-c
Z=[read(r) for r in rr]
def verify(b,side):
 A,*cc=Z[b]
 pair=cc[2*side:2*side+2]
 for i in (0,1):
  z=pair[i];v=[gp(i,x,b,c) for x,c in zip(A,z)]
  assert v[0]>=0 and v[-1]<A[-1]
  count=0
  for j in range(1,len(A)):
   d=v[j]-v[j-1]
   assert 0<=1000*d<=999*(A[j]-A[j-1])
   if side==1 and v[j]==0:continue
   cuts=[v[j-1]]+list(A[right(A,v[j-1]):left(A,v[j])])+[v[j]]
   for l,u in zip(cuts,cuts[1:]):
    k=right(A,l)-1;w=A[k+1]-A[k]
    assert l<=u<=A[k+1]
    def val(s):
     # Compute the exact quadratic up to a common integer scale at 0,1,2.
     x=(d*z[j-1]+(l-v[j-1]+s*(u-l))*(z[j]-z[j-1])) if d else z[j-1]+s*(z[j]-z[j-1])
     def interp(a):return a[k]*w+(l-A[k]+s*(u-l))*(a[k+1]-a[k])
     p,q=interp(pair[i]),interp(pair[1-i])
     return (2*side-1)*(24*rr[b]*x*w*(9*q+p)-25000000*p*q*(d or 1))
    c,e,f=map(val,(0,1,2)); assert c>=0 and e>=0
    assert (f+c-2*e)%2==0
    a=(f+c-2*e)//2; bb=e-a-c
    if a>0 and 0<-bb<2*a: assert 4*a*c>=bb*bb
    count+=1
  print('household',b,side,i,count)
def interp(b,x,i):
 A=Z[b][0]
 z=Z[b][i]
 j=right(A,x)-1
 return z[j]+F((z[j+1]-z[j])*(x-A[j]),A[j+1]-A[j])
def cost(x,i,up):
 L=interp(1,x,1+i)-F(x,20000)
 U=interp(0,x,3+i)+F(x,20000)
 assert 0<L<=U
 M=F(36*y(i),100)-F(64*(rr[up]-92000)*x,10000000)
 if up:return (max(0,-M)/L)**2+5*max(0,F(5,6*D)*U-1)**2
 return (max(0,M)/L)**2+5*max(0,1-F(5,6*D)*L)**2
def verifyP(b,up):
 a=Z[b][0]
 a=a[:right(a,140*D)]
 assert a[-1]==140*D
 hs=list(zip(*[list(map(int,row.split())) for row in (root/('witness%d%d.txt'%(b,up))).read_text().splitlines()]))
 assert len(hs)==2 and len(hs[0])==len(a)
 worst=F(-10**8)
 for i in (0,1):
  h=hs[i]
  ph=[9*p+q for p,q in zip(h,hs[1-i])]
  v=[gp(i,x,b,c) for x,c in zip(a,Z[b][3-2*up+i])]
  assert v[0]>=0 and v[-1]<=a[-1]
  if b==up:f=[cost(x,i,up) for x in a]
  for j in range(1,len(a)):
   d=v[j]-v[j-1]
   assert d>=0
   cuts=[v[j-1]]+list(a[right(a,v[j-1]):left(a,v[j])])+[v[j]]
   for k,w in enumerate(cuts):
    t=F(w-v[j-1],d) if d else F(k)
    l=min(right(a,w)-1,len(a)-2)
    z=F(w-a[l],a[l+1]-a[l])
    hh=ph[l]+z*(ph[l+1]-ph[l])
    # Use the exact pointwise cost enclosure at the unfavorable endpoint
    # of the current asset cell as a constant over the entire cell.
    if b==up:G=f[j-1+up]
    else:G=(2*up-1)*(a[j-1]+t*(a[j]-a[j-1]))/D
    worst=max(worst,G+(hh/10-h[j-1]-t*(h[j]-h[j-1]))/H)
 print('maximum',b,up,float(worst))
 return worst
for b in [0,1]:
 for side in [0,1]:verify(b,side)
assert verifyP(0,1)<F('4.579')
assert verifyP(1,0)<-F('4.750')
assert verifyP(0,0)<F('.099')
assert verifyP(1,1)<F('.140')

assert F(9,16)/(F(rr[0],100000)-F('.92'))>F('4.579')
assert F(9,16)/(F(rr[1],100000)-F('.92'))<F('4.750')
assert F('.9798')**2>F('.96')
assert F('.64')*(1-F(92000,rr[1]))<F('3.7')*(1-F('.9798'))
assert (1+F('3.7')**2/5)*F('.239')<F('.894')<4*F('.36')*F(5,6)
print('PASS: independent policy inequalities, stationary bracket and moments.')
