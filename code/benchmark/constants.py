"""Cross-conditions in the curvature-three path proof."""
from fractions import Fraction as Q
if not __debug__:raise RuntimeError
def check():
 l,u,d,b=map(Q,['1.03733','1.03736','.92','.96'])
 assert Q('.944')**16 < ((l-d)/(1/b-d))**25
 assert Q('1.42')**16*((u-d)/(1/b-d))**25 < Q('1.343')**16
 assert (1/b-d)**25 > (Q('1.017')-d)**25*Q('1.42')**16
 assert Q('.976')**3*Q('1.017')**2>b
 assert Q('.979')**25<Q('.944')**9
 for x,y in (('.8','.783'),('.99','.969'),('.974','.953'),('1.035','1.012')):
  assert Q(x)*Q('.979')>Q(y)
 assert Q('1.22')**3*b>Q('1.2')**3
 assert (Q('1.36')**3*b/Q('1.2')**3)**25>Q('1.343')**27
 for p in [Q('.9'),Q('.1')]:
  f=Q('1.38')
  assert (1-p+p*f**4)**3 < Q('1.04')**3*(1-p+p*f**3)**4
 assert Q('1.22')<Q('.783')*Q('1.7')
 a=Q('1.7')
 assert Q('1.36')<=Q('1.7')*Q('.8')
 assert Q('.0064')*Q('1.04')*(1+2*a/3+a*a/3)<Q('.86')*Q('.024')
 assert min(Q('.999'),Q('1.0024'))>Q('.976')
 print('Cross-conditions for curvature three passed')
if __name__=='__main__':check()
