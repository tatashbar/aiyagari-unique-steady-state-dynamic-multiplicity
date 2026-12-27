"""Exact checks on analytical slack in the fixed 240-state proof."""
from fractions import Fraction as F
if not __debug__:raise RuntimeError('Enable assertions')
g=F('.99559'); r=F('1.06'); a=F('.6'); b=F('1.6'); m=F('.4'); beta=F('.94')
assert (g/r)**31*(1+g/r)>F('.2777')
assert 2*F('1.1e-19')/F('.2')<F('2e-18')
assert F('.18')*159*F('1e-15')<F('1e-10')
assert 5*b**5/m**6==12800
assert beta**2*r<F('.97')**2 and r<F('1.03')**2
assert F('.97')/F('.03')*(a**(-4)+F('1.5')*a**(-5)*F('1.82'))<1385
assert 2000*b**5+5<21000
assert F('2e-15')*30000*F('2.03')*F('1.5')*20000<F('1e-5')
assert (1+F('4e-18')/a)**5<1+F('1e-16')
y=F('1.82'); p=(1+y+y*y)/y**3
assert p/(3*(1+y+y*y+y**3))>F('.0278')
rL=(F(1,3)+F('.88')*F('.51'))/(F(1,3)+F('.51'))
assert rL>F('.9274') and 1/(beta*rL)-1<F('.148')
assert (1+F('4e-18')/F('.05'))**6<1+F('.000001')
assert 2*F('.35')**41/(41*(1-F('.35')**2))<F('1e-12')
print('PASS: analytical constants in the 240-state proof')
