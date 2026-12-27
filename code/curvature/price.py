"""Rational lower bound on price-comparison slack over the entire annual box."""
from fractions import Fraction as F
from itertools import product
if not __debug__: raise RuntimeError("enable assertions")
def pairs(a,b,n):
 return [(a+(b-a)*i/n,a+(b-a)*(i+1)/n) for i in range(n)]
def check(n):
 m=F('.37'); worst=F(1)
 for (q,Q),(b,B),(d,D) in product(pairs(F(1,3),F(2,3),n),pairs(F('.94'),F('.99'),n),pairs(F('.04'),F('.12'),n)):
  x=1-b+b*m*D/(q+m) # maximum of 1 - beta R_L
  U=B*Q/(1-B+B*d)   # maximum of stationary demand S
  t=B*D/(1-B+B*D)   # maximum of beta delta /(1-beta d)
  assert 0<x<1
  lower=b-F('.63') - B*Q*m/(Q+m)*t - F('.9')*x - (U+F('.9'))*x*x/(2*(1-x))
  worst=min(worst,lower)
 return worst
if __name__=='__main__':
 val=check(10)
 print('lower price slack',val,float(val))
 assert val>F('.039')
