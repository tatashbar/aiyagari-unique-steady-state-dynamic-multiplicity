"""Exact polynomial identities and sign checks for gamma=2, beta=.96.
Python 3, standard library. Coefficients are ordered by ascending degree.
"""
from fractions import Fraction as Q

def test(ok):
    if not ok:
        raise ArithmeticError("failed stationary check")

def add(*args):
    c=[0]*max(map(len,args))
    for a in args:
        for i,t in enumerate(a):
            c[i]+=t
    while len(c)>1 and not c[-1]:
        c.pop()
    return c

def prod(*args):
    c=[1]
    for a in args:
        v=[0]*(len(a)+len(c)-1)
        for i,t in enumerate(a):
            for j,u in enumerate(c):
                v[i+j]+=t*u
        c=v
    return add(c)

b=Q(24,25)
d=Q(1,1000)
r=Q(3,128)
lo=Q('.03')
mid=Q('.15')
hi=Q('.24')
ys=[Q(t,3200000) for t in (3424000,605950,525117,108)]
y0,y1,y2,y3=ys
target=Q(2275701,400000000)
a=[Q(t) for t in ('0','.07','.041','.14256','0')]
test((r-d)*sum(a)==target)
test((target+sum(ys)+Q(3,8))*Q(2275701,721672576)==target)
test(lo**2<b*d and mid**2==b*r and hi**2==b*Q('.06'))
for i in range(4):
    test(r*a[i]+ys[i]-a[i+1]==mid**i)
test((Q('.06')-d)*(hi*y0-y1)/(Q('.06')+hi)>Q('.013')>target)
test(hi/b==Q(1,4))
test(min(y0,y1/hi,y2/hi**2)>Q('.5'))
test(3*y2/(4*b*hi)>Q('.53'))
test(sum(y*Q('.06')**(3-i) for i,y in enumerate(ys))<Q('.011'))
test(hi*Q('.75')<Q('.5'))
test(lo*y2>y3 and mid*y0<y1 and (r-d)*y2<target)

x=[0,1]
R=[0,0,1/b]

def spell(start):
    # Construct the common denominator D and initial consumption numerator N.
    D=N=[0]
    weight=[1]
    for t in range(start,4):
        D=add(prod(D,R),weight)
        N=add(prod(N,R),[ys[t]])
        weight=prod(weight,x)
    # Wealth numerators A, summed over all positions before the reset.
    A=S=[0]
    weight=[1]
    for t in range(start,4):
        A=add(prod(R,A),prod([ys[t]],D),prod([-1],N,weight))
        S=add(S,A)
        weight=prod(weight,x)
    test(A==[0])
    return add(prod(add(R,[-d]),S),prod([-target],D)),D

P=[-62208,-476928,-253576728,11169302280,415426790625,
   380673837500,769541500000,384531250000,334375000000]
H=[7776,7776,-1360948725,-1418966850,42329062500,47339843750,47339843750]
U0,D0=spell(0)
U1,D1=spell(1)
B0=prod([400000000],[0,0,0,1],[24,25],[576,0,625])
B1=prod([400000000],[0,0,1],[576,600,625])
test(prod(B0,U0)==prod(D0,[-3,20],P))
test(prod(B1,U1)==prod(D1,H))
test(all(t>0 for t in P[3:]) and all(t<0 for t in P[:3]))
test(sum(t*lo**(j-2) for j,t in enumerate(P[:5]))>370000000)
test(H[3]<0 and H[0]>0 and H[1]>0 and min(H[4:])>0)
test((H[0]+H[1]*mid)/lo**2+H[2]+sum(H[j]*mid**(j-2) for j in range(4,7)) < -214000000)
print('PASS: stationary calibration, return bounds, reset and split inequalities.')
print('PASS: exact free-spell identities, P/x^2 > 370000000 and H/x^2 < -214000000 on their required ranges.')
