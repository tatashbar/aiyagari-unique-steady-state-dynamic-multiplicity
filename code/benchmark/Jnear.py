"""Conditional spread bounds at curvature five on the stock corridor [1,1.16]."""
import Jbound as jb
from Jbound import F, Q, B, beta, alpha, d, m, price, step, cash, root
assert __debug__
def check():
    Z=jb.Z=F(116,100)
    A=jb.A=[Q*j*j//30000 for j in range(601)]
    assert A[-1]==12*Q
    M=[{i:cash(i,up) for i in range(17)} for up in (False,True)]
    L={0:[[4*Q//5 for a in A] for e in (0,1)]}
    U={16:M[1][16]}
    for _ in range(155):
        L[0]=step(5,L[0],M[0][0],0,False)
        U[16]=step(5,U[16],M[1][16],16,True)
    assert L[0][1][0]>=966*Q//1000
    p=F(317,10000);r=price(Z,False)[1]
    assert (1-p)**5*r**4>=beta
    t=F(11,10);w=price(t,True)[0]
    for x in [F(1),Z]:
        assert (d*(1-p)-1)*x+(1/alpha-p)*m*w*(1+alpha*(x/t-1))-F(883,1000)/B<F(4,100)
    for i in range(1,17):
        k=9*i//10
        L[i]=step(5,L[k],M[0][i],k,False)
    for i in reversed(range(16)):
        k=min(i+4,16)
        U[i]=step(5,U[k],M[1][i],k,True)
    # Shift by 3, with a cash increment at least 8/3.
    assert 3*(r-F(8,9))>=F(2,5)*price(Z,True)[0]
    assert U[16][0][-1]<=154*Q//100
    assert 3*F(1,12)*(1-F(80,154))<F(13,100)
    assert beta*r>=F(9978,10000)**5
    # Relative Ramsey wage equals ((R-d)/m)^(9/16).
    assert F(962,1000)**16<((F(103360,100000)-d)/m)**9
    assert F(9624,10000)**16>((F(103364,100000)-d)/m)**9
    targets=[(0,1285),(100,1260),(102,1210),(104,1195),(106,1180),
             (108,1171),(110,1165),(115,1157)]
    for cutoff,target in targets:
        best=0
        for i in range(16):
            for j in range(600):
                h=U[i+1][1][j+1]
                if 9624*h*100<cutoff*9978*Q: continue
                a=A[j]; l=L[i][0][j]; y=U[i+1][0][j+1]
                if a>0: z=10**6+(3*10**6*Q*(y-8*Q//10)+a*y-1)//(a*y)
                else: z=10**12
                best=max(best,min((10**6*h+l-1)//l,z))
        print('curvature 5 cutoff',cutoff,'compact bound times 1e6',best)
        assert best<=1000*target
    x=F(1285,1000)
    nh=(1+9*x**(-5))/10
    nl=(9+x**(-5))/10
    M=10**12
    a=root(nh.denominator*M**5,nh.numerator,5)
    b=root(nl.denominator*M**5,nl.numerator,5)+1
    assert F(a-b,M)>F(3,4)*(x-1)
    D=F(46,1000)
    assert (1-p)*F(3,4)*D+p*F(4,10)>D
    assert F(4,5)*price(Z,True)[0]<=1
    assert D*F(962,1000)>F(32,1000)*F(135,100)
if __name__=='__main__':check()
