"""Proof of the conditional quadratic bound at curvature four. Run beside local.py.
Requires Python 3 and GNU g++ with checked signed integer arithmetic.
"""
from local import units,root,num,powi,I,N,one
from fractions import Fraction as Fr
from energy import price
g=4
B,R,state=units(g)
G=root(num(960)*R,g);S=I(N*9//16)/(R-num(920))
K=I(94*N//10000);h=I(9917*N//10000);m=num(22);tau=num(784);zero=I(0)
def emit(*xs): print(*[y for x in xs for y in (x.l,x.h)])
def pricebox(v,w):
 f,e,z=[I(lo.l,hi.h) for lo,hi in zip(price(w),price(v))]
 r=num(920)+(R-num(920))*z;e=(R-num(920))*e
 u=root(r/R,4)
 return [I(v,w),f,e,r,h*e*tau*S,tau,*[R*G*powi(u,4-j) for j in range(4)]]
def household(i,x,y):
 b=I(x,y)
 c,ds,s=state(i,b)
 ell=num(800+400*i);p=num(900-800*i)
 l=state(1,s)[0]/state(0,s)[0]
 l=I(max(l.l,N),l.h)
 H=powi(one+m*b,5)
 U=powi(one+m*ds/(one+m*b),5)
 V=powi(c,4)/H
 assert 0<c.l<=c.h<6*N
 if not i and not x:
  assert y==N//1000
  lo=state(0,I(0))[0];hi=state(1,I(0))[0]
  slack=one/powi(c,4)-num(960)*R*(num(900)/powi(lo,4)+num(100)/powi(hi,4))
  assert slack.l>9*N//100
 P=[num(931 if i else 1000)]
 for J in [one,num(1360)]:
  w=one-p+p*powi(J,4)
  for k in range(1,5):
   def val(l):
    n=(one-p)*num(931)+p*powi(l,k)*powi(J,5-k)
    den=root(powi(one-p+p*powi(l,4),k)*powi(w,5-k),4)
    return (n/den).l
   P.append(I(min(val(I(l.l)),val(I(l.h)))))
 return [b,c,ell,U,H,V,*P]
def edges(db):return [0,N//1000]+list(range(db*N//1000,20*N,db*N//1000))+list(range(20*N,40*N,db*N//250))+list(range(40*N,B,db*N//50))+[B]
def data(db=50,dv=5):
 global tau
 grid=edges(db)
 steps=list(range(-78,0,dv))+list(range(0,120,dv))+list(range(120,171))
 print(len(grid)-1,len(steps)-1)
 emit(K,h)
 for v,w in zip(steps,steps[1:]):
  tau=num(784 if v<120 else 763 if v<135 else 737 if v<150 else 715 if v<160 else 700)
  emit(*pricebox(v*N//1000,w*N//1000))
 for i in (0,1):
  for x,y in zip(grid,grid[1:]):emit(*household(i,x,y))

def main():
 from pathlib import Path
 import tempfile,subprocess,contextlib,io
 from law import majorize
 assert __debug__ and N==10**14 and B==95*N

 assert Fr('.922')**16 < (Fr('.11552')*600/73)**25
 assert Fr('1.17')/Fr('.922')<Fr('1.42')
 assert Fr('.11552')**25>Fr('.1044')**25*Fr('1.17')**16
 assert Fr('.9722')**4*Fr('1.0244')**3>Fr('.96')
 for a,b in [(800,776),(860,834)]:
  assert Fr('.922')**9*a**25>b**25
 for p in (Fr('.1'),Fr('.9')):
  x=Fr('1.36')
  assert (1-p+p*x**5)**4 < Fr('1.05')**4*(1-p+p*x**4)**5
 assert Fr('1.2')**25*Fr('1.17')**9<Fr('1.27')**25
 assert Fr('1.27')**4<Fr('.96')*(Fr('.776')*Fr('1.7'))**4
 for j in range(100):
  z=Fr('1.7')*Fr(j+1,100)
  assert (1-Fr(j,100))*(1+3*z/4+z*z/2+z**3/4)<Fr('1.3')
 assert Fr('1.05')*Fr('.0094')*Fr('1.3')/Fr('.0278')<Fr('.47')
 assert Fr('.0278')*Fr('1.0244')>Fr('.02847')
 buf=io.StringIO()
 with contextlib.redirect_stdout(buf):data()
 grid=edges(50)
 n=len(grid)-1
 with tempfile.TemporaryDirectory() as d:
  exe=Path(d)/'direct4'
  subprocess.run(['g++','-O3','-std=c++17','-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',str(Path(__file__).with_suffix('.cpp')),'-o',str(exe)],check=True)
  rows=subprocess.check_output([str(exe)],input=buf.getvalue().encode()).splitlines()
 costs=[list(map(int,row.split())) for row in rows]
 assert len(costs)==2*n and all(len(row)==90 and min(row)>=0 for row in costs)
 vals=[majorize(4,grid,[list(z[:n]),list(z[n:])])/10**10 for z in zip(*costs)]
 mx=max(vals)
 print('Curvature 4 conditional cost',mx,float(mx),'bin',vals.index(mx))
 print([round(float(v),5) for v in vals]);assert mx<Fr(947,1000)
if __name__=='__main__':main()
