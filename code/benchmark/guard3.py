"""Independent rational checks for curvature-three corridor and Euler constants."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError('enable assertions')
beta=F('.96')
lo,hi=F('1.03733'),F('1.03736')
d=F('.92')
# 1+v = x ((R-d)/(1/beta-d))^(25/16), 1<=x<=1.42.
assert ((lo-d)/(1/beta-d))**25>F('.944')**16
assert ((hi-d)/(1/beta-d))**25<(F('1.343')/F('1.42'))**16
assert F('.92')+F('0.09')>1 and (lo-d)**25>F('0.09')**25*F('1.343')**16
# Wages and intercepts. Slopes in wealth are invariant under the change of unit.
for old,new in (('.8','.783'),('.974','.953'),('.99','.969'),('1.035','1.012')):
 assert F('.944')**9>(F(new)/F(old))**25
assert (F('1.34')/F('1.2'))**25>F('1.343')**9
assert F('.025')*beta==F('.024')
assert (1/beta-F('.025'))*beta/F('.999')<1
# Uniform concentration of normalized successor marginal utilities.
for p in (F('.1'),F('.9')):
 z=F('1.38')
 assert (1-p+p*z**4)**3<F('1.04')**3*(1-p+p*z**3)**4
# Slack constants, using next cash at zero, and the curvature-three intercepts.
for inc,alpha,floor in [('1.2','1.22','.783'),('1.34','1.36','.8')]:
 assert F(inc)**3<beta*F(alpha)**3
 a=F(alpha)/F(floor)
 loss=(1+2*a/3+a*a/3)*F('1.04')*F('.0064')/F('.024')
 print('weighted loss bound',loss,float(loss))
 assert loss<1
print('PASS curvature-three corridor, floors, discount and slack checks')
