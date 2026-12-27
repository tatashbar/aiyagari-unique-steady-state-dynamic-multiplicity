"""Rational checks for the narrow-risk full-support example."""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError('Enable assertions')
alpha=Q('.36')
delta=Q('.08')
beta=Q('.96')
lo=Q('.991')
hi=Q('1.009')
assert (lo+hi)==2 and hi>lo>0
# The stationary lower bound in Section 11 strictly exceeds one.
assert (1-beta)*alpha/(1-alpha)>delta*(1-lo)
# W = wage at feasible capital ceiling divided by wage at Ramsey capital.
x=(1/beta-(1-delta))/(alpha*delta)
assert alpha/(1-alpha)==Q(9,16)
assert x==Q(1825,432)
H=Q('1.019')
W=Q('2.26')
assert hi/lo<H and x**9<W**16
# Use the lower bound r > 1.
assert (H-1)**2*H*W*H**4/beta**2<Q('.032')**2
assert Q('.98')**2>beta
assert Q('.032')<2*(1-Q('.98'))
print('PASS: global entropy exclusion for the narrow-risk example')
