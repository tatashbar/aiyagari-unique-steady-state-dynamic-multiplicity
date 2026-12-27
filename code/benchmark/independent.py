"""Independent integer check of stationary potential and tail certificates.
No imports from the main checkers. Supply path to stationary tables."""
from pathlib import Path
from bisect import bisect_left,bisect_right
from fractions import Fraction
import sys
if not __debug__: raise RuntimeError('enable assertions')
base=Path(__file__).resolve().parent
folder=Path(sys.argv[1]) if len(sys.argv)>1 else (base if (base/'bounds.py').is_file() else base.parent/'i3')
def table(name):
 rows=[tuple(map(int,z.split())) for z in (folder/(name+'.txt')).read_text().splitlines()]
 assert all(len(row)==len(rows[0]) for row in rows)
 return list(zip(*rows))
D=10**14
W=10**12
Z=10**22
rates=[(103900,103902),(103733,103736),(103552,103555),(103360,103364)]
thresholds=[(4707984,4739435),(4773925,4805145),(4858611,4881630),(4935976,4961501)]
def savings(row,y,i,r):
 assert all(z%100000==0 for z in row)
 s=[a*r//100000+(8+4*i)*(D//10)-c for a,c in zip(row,y)]
 assert 0<=s[0] and s[-1]<=row[-1] and list(s)==sorted(s)
 return s
def check_mean(g,h,r,T):
 A,*b=table('R%d_%d'%(g,r))
 v=table('p%d_%d%d_mean'%(g,h,1-h))
 assert len(v)==2 and len(v[0])==len(A) and A[0]==0 and all(x<y for x,y in zip(A,A[1:]))
 sign=1-2*h
 assert sign*T*(r-92000)<sign*56250*10**6
 for i in (0,1):
  s=savings(A,b[i+2*h],i,r)
  z=[9*u+w for u,w in zip(v[i],v[1-i])]
  # (H_i - signed wealth + signed target), multiplied by 10 D
  H=[10*(u*D-sign*a*W+sign*T*D*(W//10**6)) for u,a in zip(v[i],A)]
  for j,x in enumerate(s):
   k=min(bisect_right(A,x)-1,len(A)-2)
   assert H[j]*(A[k+1]-A[k])>D*(z[k]*(A[k+1]-x)+z[k+1]*(x-A[k]))
  for k,x in enumerate(A):
   if s[0]<x<s[-1]:
    j=bisect_right(s,x)-1
    assert H[j]*(s[j+1]-x)+H[j+1]*(x-s[j])>D*z[k]*(s[j+1]-s[j])
 print('PASS signed stationary mean test',g,r,flush=True)
def check_tail(upper):
 r=rates[0][upper]
 a,*b=table('R2_%d'%r)
 v=table('tails2_%d%d4'%(upper,upper))
 def refine(z):
  return [4*x+j*(y-x) for x,y in zip(z,z[1:]) for j in range(4)]+[4*z[-1]]
 A=refine(a);n=len(A)-1
 s=[refine(savings(a,b[i+2*(1-upper)],i,r)) for i in (0,1)]
 assert A[0]==0 and A[-1]==440*D and len(v)==2 and len(v[0])==n
 def bound(i,k):
  if k<0:return Z//2
  if k==n:return 0
  return v[i][k]
 j=[0,0]
 for k,x in enumerate(A[:-1]):
  successor=[]
  for i in (0,1):
   while j[i]<=n and s[i][j[i]]<=x:j[i]+=1
   index=j[i]-1 if upper or not j[i] else min(n,j[i])
   successor.append(bound(i,index))
  for i in (0,1):
   assert (2*upper-1)*(10*v[i][k]-9*successor[i]-successor[1-i])>0
 if upper:
  for x,target in zip((35,40,45,50),(52900000,1320000,19600,168)):
   k=bisect_left(A,4*x*D)
   num=sum(min(row[:k]) for row in v)
   assert Fraction(num,Z)<Fraction(target,10**14)
   print('PASS weak upper tail',x,Fraction(num,Z),flush=True)
 print('PASS strict tail recursion, upper =',upper,flush=True)
if __name__=='__main__':
 for g,prices in enumerate(rates,2):
  for h,r in enumerate(prices):check_mean(g,h,r,thresholds[g-2][h])
 for u in (0,1):check_tail(u)
