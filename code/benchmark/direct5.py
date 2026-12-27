"""Proof of the conditional quadratic bound at curvature five. Run beside local.py.
Requires Python 3 and GNU g++ with checked signed integer arithmetic.
"""
from local import units,root,num,powi,I,N,one
from fractions import Fraction as Fr
from energy import price
g=5
B,R,state=units(g)
G=root(num(960)*R,g);S=I(N*9//16)/(R-num(920))
K=I(135*N//10000);h=I(9880*N//10000);m=I(97*N//10000);tau=num(845);zero=I(0)
def emit(*xs): print(*[y for x in xs for y in (x.l,x.h)])
def pricebox(v,w):
 f,e,z=[I(lo.l,hi.h) for lo,hi in zip(price(w),price(v))]
 r=num(920)+(R-num(920))*z;e=(R-num(920))*e
 u=root(r/R,5)
 return [I(v,w),f,e,r,h*e*tau*S,*[R*G*powi(u,5-j) for j in range(5)]]
def household(i,x,y):
 b=I(x,y)
 c,ds,s=state(i,b)
 ell=num(800+400*i);p=num(900-800*i)
 l=state(1,s)[0]/state(0,s)[0]
 l=I(max(l.l,N),l.h)
 H=powi(one+m*b,13)
 U=powi(one+m*ds/(one+m*b),13)
 V=one-tau*powi(c,5)/H
 assert 0<c.l<=c.h<6*N
 if not i and not x:
  assert y==6*N//1000
  lo=state(0,I(0))[0];hi=state(1,I(0))[0]
  slack=one/powi(c,5)-num(960)*R*(num(900)/powi(lo,5)+num(100)/powi(hi,5))
  assert slack.l>9*N//100
 P=[num(917 if i else 1000)]
 for J in [one,num(1285),num(1039),num(1210),num(1157),num(1026),num(1012),num(1105),num(1058),num(1052),num(1048),num(1144),num(1132),num(1080)]:
  w=one-p+p*powi(J,5)
  for k in range(1,6):
   def val(l):
    n=(one-p)*num(917)+p*powi(l,k)*powi(J,6-k)
    den=root(powi(one-p+p*powi(l,5),k)*powi(w,6-k),5)
    return (n/den).l
   P.append(I(min(val(I(l.l)),val(I(l.h)))))
 return [b,c,ell,U,H,V,*P]
def edges(db):return [0,6*N//1000]+list(range(db*N//1000,20*N,db*N//1000))+list(range(20*N,40*N,db*N//250))+list(range(40*N,B,db*N//50))+[B]
def data(db=10,dv=4):
 grid=edges(db)
 steps=list(range(-1020,-220,50))+list(range(-220,-100,20))+list(range(-100,380,10))+list(range(380,401,2))
 print(len(grid)-1,len(steps)-1)
 emit(K,h)
 for v,w in zip(steps,steps[1:]):emit(*pricebox(v*N//10000,w*N//10000))
 for i in (0,1):
  for x,y in zip(grid,grid[1:]):emit(*household(i,x,y))

def main():
 from pathlib import Path
 import tempfile,subprocess,contextlib,io
 from law import majorize
 assert __debug__ and N==10**14 and B==90*N
 z=Fr('.898');beta=Fr('.96')
 assert z**16<(Fr('.11360')*600/73)**25 and Fr('1.04')/z<Fr('1.16')
 assert Fr('.11360')**25>Fr('.11')**25*Fr('1.04')**16
 assert Fr('.0317')*Fr('1.03')>Fr('.0325')
 assert Fr('.966')*Fr('.962')>Fr('.929') and Fr('.8')*Fr('.962')>Fr('.769')
 assert Fr('1.04')**9*Fr('.8')**25 < (Fr('.929')/Fr('1.144'))**25
 for y,j in [(81,1144),(82,1132),(84,1105),(86,1080),(91,1058),(100,1052),(110,1048),(135,1039),(200,1026),(440,1012)]:
  assert max(Fr('.929'),Fr(y,100)+Fr('.055')*Fr('.962'))>=Fr(y,100)*Fr(j,1000)
 x=Fr('.855')/Fr('.8')
 def nth(t):
  v=root(I(t.numerator*N//t.denominator,-(-t.numerator*N//t.denominator)),5)
  return Fr(v.l,N),Fr(v.h,N)
 hi=nth(10/(1+9*x**(-5)))[0];lo=nth(10/(9+x**(-5)))[1]
 assert hi-lo>Fr('.795')*(x-1)
 assert Fr('.0317')*Fr('.4')+Fr('.9683')*Fr('.795')*Fr('.055')>Fr('.055')
 for p in (Fr('.1'),Fr('.9')):
  x=Fr('1.285')
  assert (1-p+p*x**6)**5<Fr('1.06')**5*(1-p+p*x**5)**6
 assert Fr('1.2')**25*Fr('1.04')**9<Fr('1.22')**25
 assert Fr('1.22')**5<beta*(Fr('.769')*Fr('1.7'))**5
 for j in range(100):
  t=Fr(j+1,100)*Fr('1.7')
  assert (1-Fr(j,100))*sum(Fr(5-i,5)*t**i for i in range(5))<Fr('1.27')
 assert Fr('1.06')*Fr('.0135')*Fr('1.27')/Fr('.0317')<Fr('.58')
 print('Curvature five scalar bounds passed',flush=True)
 buf=io.StringIO()
 with contextlib.redirect_stdout(buf):data()
 grid=edges(10)
 n=len(grid)-1
 with tempfile.TemporaryDirectory() as d:
  exe=Path(d)/'direct5'
  subprocess.run(['g++','-O3','-std=c++17','-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',str(Path(__file__).with_suffix('.cpp')),'-o',str(exe)],check=True)
  rows=subprocess.check_output([str(exe)],input=buf.getvalue().encode()).splitlines()
 costs=[list(map(int,row.split())) for row in rows]
 assert len(costs)==2*n and all(len(row)==80 and min(row)>=0 for row in costs)
 vals=[majorize(5,grid,[list(z[:n]),list(z[n:])])/10**10 for z in zip(*costs)]
 mx=max(vals)
 print('Curvature 5 conditional cost',mx,float(mx),'bin',vals.index(mx))
 assert mx<Fr(998,1000)
if __name__=='__main__':main()
