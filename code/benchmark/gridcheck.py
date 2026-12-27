"""Independent integer check of all proposed curvature-three upper arrays.
Pass the folder containing u1430000.txt etc. as the first argument."""
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("enable assertions")
Q=10**10
N=Q//2500
H=Q*Q
folder=Path(sys.argv[1])
total=0
for z in (143,144,146,148,151,155,160,165,175,185,200,225):
    A=[tuple(map(int,row.split())) for row in
       (folder/('u%d.txt'%(z*10000))).read_text().splitlines()]
    assert len(A)==9201
    # w times H is enclosed to a unit using exact bisection.
    a=H;b=2*H
    while b-a>1:
        k=(a+b)//2
        if k**25*100**9>=H**25*z**9:
            b=k
        else:
            a=k
    assert (600*H*23//25*z+7300*a)**2>=(600*z*H)**2*24//25
    R=600*z*H
    rlo=552*z*H+7300*a
    rhi=552*z*H+7300*b
    checked=0
    for j,v in enumerate(A):
        assert len(v)==2 and min(v)>0
        for i,s in enumerate(v):
            # Upper cash less proposed consumption, in units R*Q.
            d=j*N*rhi+(4+2*i)*120*z*b*Q-s*R
            if d<=0:
                continue
            k=(d+N*R-1)//(N*R)
            assert 0<k<len(A)
            x=A[k][i];y=A[k][1-i]
            # Equivalent cubed power-mean test, without a rounded cube root.
            assert 24*rlo*s**3*(9*y**3+x**3)>=250*R*(x*y)**3
            checked+=1
    print(z,checked)
    total+=checked
print("total verified positive saving tests",total)
