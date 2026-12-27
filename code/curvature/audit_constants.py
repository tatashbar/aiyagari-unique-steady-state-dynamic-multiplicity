"""Independent rational checks of stationary and high-curvature thresholds."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError("enable assertions")
a,b,d=F('.36'),F('.96'),F('.92')
Q=a/(1-a)
lo=F('.979')
assert (Q+F('.2')*d)/(Q+F('.2'))>lo
assert lo**3>b**2
assert F('.4')/(lo-F('.9'))<F('5.1')
# For g in (1,2.5), g'(R) >= b/2.5 over the feasible interval
assert F('1.2')*b/F('2.5')>F('.3')
assert F('1.2')-F('.3')/b==F('.8875')
# N_H(.8,.9) > .8879. Verify by upper square root bounds.
def sqrtbound(x,n=10**13):
 from math import isqrt
 k=isqrt((n*n*x.numerator)//x.denominator)
 assert F(k,n)**2<=x<F(k+1,n)**2
 return F(k+1,n)
def greater_mean(x,y,z):
 xx=(z/x)**5
 yy=(z/y)**5
 return sqrtbound(xx)+9*sqrtbound(yy)<10
assert greater_mean(F('.8'),F('.9'),F('.8879'))
assert greater_mean(F(1),F('1.25'),F('1.21'))
assert F('1.5')**15 < F('1.39')**10*F('1.125')**24
assert F('3.5')*F('.09')*F('1.39')<F('.44')
assert F('.22')*F('.5')*F('5.1')==F('.561')
assert 4*F('.384')*F('.4488')>(F('.26')+F('.561'))**2
assert F('.22')*F('.25')*F('5.1')<F('.281')
assert F('.384')*F('.8')>F('.3')>F('.281')
print('PASS stationary curvature thresholds')
# Production test
p=1-a
L=F('.91')
assert ((F('1.035')-d)/(1/b-d))**25 > L**16
assert L**16*F('1.0622')**25<1<L**36*F('1.1456')**25
assert (L+p*d*b)*F('.0622')/F('.1456')>F('.629')
assert p*F('.8')*(1+Q*(1/b-1)/(1/b-d))<F('.611')
# Sharp high-curvature polynomial inequalities after factoring (t-1)/t
assert 41**2<4*9*50
print('PASS high curvature technology and scalar thresholds')
