from fractions import Fraction as F
r=F(3,128)
d=F(1,1000)
g=F(3,20)
beta=F(24,25)
assert beta*r==g*g
A0=list(map(F,['0','.07','.041','.14256','0']))
y=[g**i+A0[i+1]-r*A0[i] for i in range(4)]
s=sum(A0)
target0=(r-d)*s
a=target0/(target0+sum(y)+F(3,8))
