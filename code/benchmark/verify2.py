"""Default verifies gamma=2. Optional --others verifies the local root signs at gamma=3,4,5."""
from bounds import verify,rates
from poisson import bracket
from moments2 import test
import sys
if __name__=='__main__':
 for ga in (rates if '--others' in sys.argv else [2]):
  for r in rates[ga]:verify(ga,r)
  bracket(ga)
 test()
 print('PASS: continuous policies, clearing signs and gamma=2 stationary bounds')
