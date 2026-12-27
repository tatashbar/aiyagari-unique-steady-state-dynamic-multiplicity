"""Interval inputs to the large-departure quadratic test."""
from local import *
from law import majorize
from energy import price
from pathlib import Path
import subprocess, tempfile
def line(f,*a):
 print(*(v for x in a for v in (x.l,x.h)),file=f)
def prep(path,db,dv):
 B,R,state=units(3)
 G=root(num(960)*R,3);S=I(N*9//16)/(R-num(920))
 grid=list(range(0,15*N,db*N//1000))+list(range(15*N,30*N,db*N//500))+list(range(30*N,B,db*N//200))+[B]
 vgrid=sorted(set(list(range(-56,0,dv))+list(range(0,343,dv))+[343]))
 with open(path,'w') as out:
  print(len(grid)-1,len(vgrid)-1,file=out)
  for a,l in zip(vgrid,vgrid[1:]):
   v=I(num(a).l,num(l).h)
   f,e,z=[I(x.l,y.h) for x,y in zip(price(v.h),price(v.l))]
   r=num(920)+(R-num(920))*z;e=e*(R-num(920))
   line(out,v,f,e,r,e*S,r*G,root(R*powi(r,2),3)*G,root(powi(R,2)*r,3)*G)
  for i in (0,1):
   p=num(900-800*i)
   for x,y in zip(grid,grid[1:]):
    b=I(x,y)
    c,ds,s=state(i,b)
    L=state(1,s)[0]/state(0,s)[0]
    H=powi(one+num(37)*b,3)
    U=powi(one+num(37)*ds/(one+num(37)*b),3)
    V=one-num(843)*powi(c,3)/H
    coeff=[]
    for J in [one,num(1380)]:
     for j in (1,2,3):
      # minimize in L by separate concavity of the monomial
      def calc(t):
       l=I(t)
       return (one-p+p*powi(l,j)*powi(J,4-j))/(powi(root(one-p+p*powi(l,3),3),j)*powi(root(one-p+p*powi(J,3),3),4-j))
      coeff.append(I(min(calc(L.l).l,calc(L.h).l)))
    line(out,b,c,H,U,V,*coeff)
 return grid,vgrid
if __name__=='__main__':
 import sys
 db,dv,dd=map(int,sys.argv[1:] or (40,8,60))
 with tempfile.TemporaryDirectory() as d:
  src=Path(__file__).with_name('large.cpp')
  exe=d+'/run'
  subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off',str(src),'-o',exe],check=True)
  grid,vg=prep(d+'/in',db,dv)
  with open(d+'/in') as f,open(d+'/out','w') as out:
   subprocess.run([exe,str(dd)],stdin=f,stdout=out,check=True)
  lines=Path(d+'/out').read_text().splitlines()
  assert len(lines)==len(vg)-1
  mx=0
  for j,row in enumerate(lines):
   cost=list(map(int,row.split()))
   n=len(grid)-1
   assert len(cost)==2*n and min(cost)>=0
   val=majorize(3,grid,[cost[:n],cost[n:]])/10**7
   print(vg[j],float(val),max(cost)/1e7,flush=True)
   mx=max(mx,val)
  print('MAX',mx,float(mx))
  assert mx*1000<963
