from egmproof import *
from pathlib import Path
base_dir=Path(__file__).resolve().parent
N=60;M=9000;unit=P//2500
assert unit*2500==P and Q(unit*M,P)<K*min(ell)
assert A==[i*unit for i in range(M+1)]
def ceil(x):return -((-x.numerator)//x.denominator)
def threshold(V,Z):
 p=beta*R(Z)
 def grow(a,b):
  return (10*a*b*p.denominator+(9*b+a)*p.numerator-1)//((9*b+a)*p.numerator)
 return [[x+grow(a,b) for x,a,b in zip(A,V[i],V[1-i])] for i in range(2)]
def cash(v,up):
 r=R(v,up);W=wage(v)[up]
 rn=r.numerator;rd=r.denominator
 ax=[(x*rn+(rd-1 if up else 0))//rd for x in A]
 return [[m+x for x in ax] for m in [(ceil if up else floor)(y*P*W) for y in ell]]
def superc(Z,save=False):
 name=base_dir/('cap%d.txt'%int(Z*100000))
 m=cash(Z,True);l=cash(Z,False)
 if save:
  import numpy as np
  m0=np.array(m)/P;l0=np.array(l)/P
  q=np.zeros((2,len(A)),dtype=int)
  for t in range(600):
   u=m0-q/2500
   T=np.array(A)[None,:]/P+10*u*u[::-1]/(9*u[::-1]+u)/float(beta*R(Z))+1e-8
   Qs=np.array([np.maximum(0,np.searchsorted(np.maximum.accumulate(row),z)-1) for row,z in zip(T,l0)])
   if np.array_equal(Qs,q):break
   q=Qs
  name.write_text(''.join('%d %d\n'%tuple(row) for row in q.T))
 rows=list(zip(*[list(map(int,s.split())) for s in name.read_text().splitlines()]))
 assert len(rows)==2 and len(rows[0])==len(A)
 assert all(0<=j<=M for row in rows for j in row)
 V=[[a-A[j] for a,j in zip(row,q)] for row,q in zip(m,rows)]
 assert min(map(min,V))>0
 D=threshold(V,Z)
 for row,q,land in zip(D,rows,l):
  assert all(j==0 or row[j]<=a for a,j in zip(land,q))
  for i in range(1,len(row)):row[i]=max(row[i],row[i-1])
 return D
DEN=10**22
def laws(D,b):
 prev=[{0:DEN//2},{0:DEN//2}]
 all_laws={}
 for i in range(N,0,-1):
  all_laws[i]=prev
  if i==1:break
  v=b[i]
  r=R(v);rn=r.numerator;rd=r.denominator;w=wage(v)[0]
  next_states=[{},{}]
  for st,(law,row,y) in enumerate(zip(prev,D,ell)):
   m=int(P*w*y)
   for k,p in law.items():
    j=max(0,bisect.bisect_right(row,m+A[k]*rn//rd)-1)
    for l,z in enumerate(next_states):z[j]=z.get(j,0)+p*(9 if l==st else 1)
  for z in next_states:
   for j,p in z.items():z[j]=p//10
   z[0]=z.get(0,0)+DEN//2-sum(z.values())
   assert z[0]>=0
  prev=next_states
 return all_laws
def residualLaw(S,v,x,law):
 r=R(v);rn=r.numerator;rd=r.denominator;w=wage(v)[0]
 C=G=0
 for row,y,state in zip(S,ell,law):
  m=int(P*w*y)
  for j,p in state.items():
   a=A[j];C+=p*interp(row,m+a*rn//rd)
   G+=p*a
 assert Q(G,P*DEN)<K
 return F(v,1)-Q(C,P*DEN)/K-(1-beta)*r*(v-Q(G,P*DEN)/K)-x
def attempt(Z,U,save=False):
 D=superc(Z,save)
 print('Super solution',float(Z),flush=True)
 B=[U]+[Q(1)]*N
 Vt=path(U)
 name=base_dir/('forced%d.txt'%int(Z*100000))
 if save:lines=[]
 else:lines=[list(map(Q,line.split())) for line in name.read_text().splitlines()]
 for k in range(16):
  W=laws(D,B)
  V=Vt
  if save:lines.append([])
  x=U
  for i in range(1,N+1):
   S=endogenous(V,x)
   if save:
    a=Q('1.016')
    if residualLaw(S,a,x,W[i])>=0:break
    b=Z
    if residualLaw(S,b,x,W[i])<0:a=Z
    else:
     # secant
     fa=residualLaw(S,a,x,W[i]);fb=residualLaw(S,b,x,W[i])
     for j in range(5):
      v=Q(int((a-(b-a)*fa/(fb-fa))*10**7),10**7)
      if v<=a or v>=b:break
      E=residualLaw(S,v,x,W[i])
      if E>=0:b=v;fb=E
      else:a=v;fa=E
     if b-a>Q(1,10**6):
      v=b-Q(1,10**6)
      if residualLaw(S,v,x,W[i])<0:a=v
    if a<=Q('1.016'):break
    lines[k].append(a)
   else:
    if i>len(lines[k]):break
    a=lines[k][i-1]
   assert Q('1.016')<a<=Z
   assert residualLaw(S,a,x,W[i])<0
   if a==Z:
    print('PASS',float(Z),'to',float(U),k,i,flush=True)
    if save:name.write_text(''.join(' '.join(map(str,r))+'\n' for r in lines))
    return True
   B[i]=max(a,B[i]);V=evalC(S,B[i]);x=B[i]
  if save:print(k,i,float(x),float(min(B[:i])),flush=True)
  if k>=1 and lines[k]==lines[k-1]:break
 if not save:raise AssertionError
 return False
