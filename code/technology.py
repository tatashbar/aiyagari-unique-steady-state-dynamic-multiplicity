import sympy as s
r,d,g,a,e,A,B,C=s.symbols('r d g a e A B C')
D=(r+g)*(r**2+g**2);L=1-r-g+r**2+r*g+g**2;J=r*(1+a)-(1-a)*d
U=[0,A,B,C,0]
M=[(-1)**i*(a*(g**i+U[i+1]-r*U[i])-(1-a)*(r-d)*U[i]) for i in range(4)]
q=a-(2*a+e)*g/(r+g)+J*(r*r*A-r*B+C)/D
v=0; f=A+B+C
for i in range(4):
 v=r*v+M[i]-g**i*(q+i%2*e)
 f+=(-1)**i*v
assert s.cancel(v)==0
B1=1+a+(r-1)*J-J*r*r*L/D;B2=1+a-J+J*r*L/D;B3=1+a-J*L/D
assert s.cancel(f-((2*a+e)*g*(1+g*g)/(r+g)+B1*A+B2*B+B3*C))==0
assert s.cancel(B1.subs(d,0)*D/(1+a)-g**3-r**2*g*(g**2-g+1)-r*g**2*(1-g))==0
assert s.cancel(B2.subs(d,0)*D/(1+a)-g**3-r**2-r*g**2*(1-g))==0
assert s.cancel(r*L-D-r*(1-r-g-g**3/r))==0
print('passed')
from fractions import Fraction as Q
r0=Q(4524,100000)
beta=Q(24,25)
lhs=1-r0-(1+r0/beta)*(1+beta*r0)/2
assert lhs>0 and lhs**2<(1+beta)**2*beta*r0
print("PASS. Alternating derivative identities and rational cutoff.")
