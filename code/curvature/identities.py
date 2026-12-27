"""Independent checks of the polynomial reductions and reset constants."""
from fractions import Fraction as F
if not __debug__:raise RuntimeError('enable assertions')
def poly(c,h):
 s=0
 for a in reversed(c):s=a+h*s
 return s
# Cross-multiply. Both sides have degree at most 11, so 12 values suffice.
for h in range(12):
 w=1+h; P=F(2,3)*(1-F(1,w**3)); f=w*w-1
 T=P*(w**5-1); J=f-P
 assert 225*w**6*(F('.36')*T-J*J)==h*h*poly([810,4860,7605,2850,-3493,-3612,-519,720,369,54],h)
 assert 75*w**3*(F('.52')*T-f*f)==h*h*poly([90,-30,-185,5,203,133,26],h)
R=1/F('.94')
assert 2*R*(R-1)*F('4.1')*F('.888')<F('.495')
v=[F('.008')**2+F('.03')*F('.97')*F(t)**2 for t in ('.04','.11','.28')]
assert all(x>F(t)**2 for x,t in zip(v,('.01','.020','.048')))
assert sum(a*b for a,b in zip(v,[2,16,6]))/24>F('.029')**2
assert F('.999')*F('.06019')**2>F('.06')**2
assert F('.999')*F('.05560')**2>F('.055')**2
print('PASS: polynomial identities, adjusted reset margin and innovation bounds')
