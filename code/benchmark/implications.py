"""Translate the aggregate bounds without rounding fractional powers."""
from fractions import Fraction as F
if not __debug__:raise RuntimeError('enable assertions')
R=F('1.03902')
assert F('.12')**2 > F('1.84')**2*(R-F('.8'))**2*(1-R**-2)
assert F('.12')>F('.5')*(R-F('.8'))
for g,m,r,v,y,z in [(4,'2.14','.11555','1.17','1.0581','1.975'),(5,'2.32','.11364','1.04','1.0142','2.086')]:
    assert F(v)**9 > F(y)**25
    assert F(m)**16*(F(r)*600/73)**25 < F(z)**16
    print('PASS curvature',g,'necessary K/S >',v,'implies Y/Y* >',y,'and K/S always <',z)
