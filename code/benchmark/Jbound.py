"""Adversarial earnings spread certificate. Run with Python 3, assertions enabled.
No external modules. All proof inequalities are integer or rational."""
from fractions import Fraction as F
from functools import lru_cache
assert __debug__
Q=10**9
d=F(23,25); beta=F(24,25); m=1/beta-d; alpha=F(9,25)
B=F(9,16)/m; p=F(215,10000)
lo=F(4,5); hi=F(6,5); L=F(86,100); Z=F(142,100)
A=[Q*j*j//16000 for j in range(401)]
assert A[-1]==10*Q and A[0]==0

def root(n,b,g):
    """Exact floor of (n/b)^(1/g), float proposal checked as integers."""
    t=int((n/b)**(1/g))
    while t**g*b>n: t-=1
    while (t+1)**g*b<=n: t+=1
    return t

@lru_cache(None)
def price(x,up):
    v=x**9
    w=F(root(Q**25*v.numerator,v.denominator,25)+up,Q)
    return w,d+m*w/x

def primitives(g):
    w,r=price(Z,False)
    assert (1-p)**g*r**(g-1)>=beta
    assert (F(1,10)*lo**(-g)+F(9,10)*L**(-g))*(L-p*hi)**g<=(1-p)**g
    # F(x)-x-p*r(x)*x = [d*(1-p)-1]*x + (1/alpha-p)*m*w.
    # Replace w by its upper tangent at 1.30.
    t=F(13,10);w,_=price(t,True)
    for x in [F(1),Z]:
        assert (d*(1-p)-1)*x+(1/alpha-p)*m*w*(1+alpha*(x/t-1))-(lo+L)/2/B<F(6,100)
    # Shift comparison with additional savings 8/9 times shift.
    assert F(354,100)*(r-F(8,9))>=(hi-lo)*price(Z,True)[0]
    # For T(x)=1+.9(x-1), derivative of g(T)(F-T)-[F(T)-T(T)].
    # g(T)>=beta*r(T), |g'(T)| <= beta*m*(1-alpha)/3/(beta*r(Z)).
    h=F(9,10)
    for j in range(420):
        x=1+F(j,1000);y=x+F(1,1000)
        T=lambda u: 1+h*(u-1)
        low=price(T(y),False)[1]; high=price(T(x),True)[1]
        Dx=d*y+(m/alpha)*price(y,True)[0]-T(y)
        assert beta*low*(price(y,False)[1]-h)-h*(high-h)-m*(1-alpha)*h*Dx/(3*r)>0
        assert beta*low+low-h>1

def cash(i,up):
    x=1+F(i,100)
    def one(a,e):
        # Cash derivative has sign x*B*e-a.
        def value(q):
            w,r=price(q,up)
            return Q*w*e+r*a
        if up:
            t=max(value(F(1)),value(x))
            return -((-t.numerator)//t.denominator)
        t=value(max(x,min(Z,F(a,Q)/B/e)))
        return t.numerator//t.denominator
    return [[one(a,e) for a in A] for e in (lo,hi)]

def step(g,U,M,k,up):
    t=beta*price(1+F(k,100),not up)[1]
    Y=[]
    for i,P in enumerate((9,1)):
        T=[]
        for l,h in zip(*U):
            l=l**g;h=h**g
            T.append(root(10*l*h*t.denominator,(P*h+(10-P)*l)*t.numerator,g)+up)
        assert all(y>=x for x,y in zip(T,T[1:]))
        Y.append([])
        j=0
        for c in M[i]:
            while j<len(A) and A[j]+T[j]<=c: j+=1
            if up:
                v=c-A[max(0,j-1)]
                if j<len(A): v=min(v,T[j])
            elif j==0:
                v=c
            elif j==len(A):
                v=T[-1]+215*(c-A[-1]-T[-1])//10000
            else:
                q=A[j-1]+T[j-1]
                v=T[j-1]+(T[j]-T[j-1])*(c-q)//(A[j]+T[j]-q)
            Y[i].append(v)
    return Y

def main():
    M=[{i:cash(i,up) for i in range(43)} for up in (False,True)]
    for g,J in [(3,138),(4,136),(5,136)]:
        primitives(g)
        # L_i applies to every x>=1+i/100; U_i to every x<=1+i/100.
        L={0:[[4*Q//5 for a in A] for e in (0,1)]}
        U={42:M[1][42]}
        for _ in range(125):
            L[0]=step(g,L[0],M[0][0],0,False)
            U[42]=step(g,U[42],M[1][42],42,True)
        for i in range(1,43):
            k=9*i//10
            L[i]=step(g,L[k],M[0][i],k,False)
        for i in reversed(range(42)):
            k=min(i+6,42)
            U[i]=step(g,U[k],M[1][i],k,True)
        if g==3:
            for row,cuts in zip(L[0],[[800,843,891,937,982,1028,1076,1123,1164,1202,1241],
                                      [974,981,1000,1027,1060,1096,1135,1173,1209,1245,1285]]):
                for nom,val in zip(cuts,row[::40]):
                    assert 1000*val>=nom*Q, (nom,val)
            r=price(Z,False)[1]
            assert (r-F(25,1000))**3>=beta*r
        C=max((1000000*U[i+1][1][j+1]+L[i][0][j]-1)//L[i][0][j]
              for i in range(42) for j in range(len(A)-1))
        print('gamma',g,'compact J times 1e6 <=',C,flush=True)
        assert C<=10000*J and 354<=10*(J-100)
if __name__=='__main__': main()
