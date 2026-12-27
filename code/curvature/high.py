"""Verify the return and technology part of the high-curvature test."""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError
alpha=Q('.36')
p=1-alpha
d=Q('.92')
beta=Q('.96')
r=Q('1.035')
L=Q('.91')
assert ((r-d)/(1/beta-d))**25>L**16
# L^(-p) > 1.0622, L^(-k_max) < 1.1456
assert L**16*Q('1.0622')**25<1
assert L**36*Q('1.1456')**25>1
left=(L+p*d*beta)*Q('.0622')/Q('.1456')
right=p*Q(4,5)*(1+(1/beta-1)*alpha/(p*(1/beta-d)))
assert left>Q('.629') and right<Q('.611')
print('PASS: production test for gamma from 2 through 5 when r >= 1.035')
