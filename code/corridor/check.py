"""Nonlinear capital corridor. Run with python3 -BS check.py.
The optional --make argument regenerates witness files, requiring NumPy.
"""
from dyn import *
import sys
if not __debug__: raise RuntimeError
assert (m/(Q("1.04044")-d))**25<Q("1.016")**16
verify_tangent()
verify_cap()
assert R(cap)>1
assert prove(Q("1.22"),60)[1]=="PASS"
print("PASS: cap 1.22 via predecessor recursion")
levels=list(map(Q,["1.22","1.17","1.15","1.14","1.13"]))
for z,u in zip(levels,levels[1:]):
 assert attempt(z,u,"--make" in sys.argv)
print("PASS: 1 <= K/K_R < 1.13 at all dates")
