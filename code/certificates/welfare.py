"""Economic implications of the two proven transition boxes.
Run after verifying transition.py. Uses no approximate numerical decisions.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from unique import I,q,Y,Z,O,S
from params import a as alpha, d,r,g,A0,beta,s
from transition import prefixes,center,radius,r as error

def box(x,e):return I(q(x-e).l,q(x+e).u)
def tight(x,places=5):
    m=10**places
    return (x.l*m//S,-((-x.u*m)//S))
def power(x):
    # Binomial series. Tail <= (1/4)^45/(1-1/4)<10^(-24).
    z=x-O
    assert max(abs(z.l),abs(z.u))*4<=S and 0<alpha<1
    t=w=O
    for i in range(1,45):
        t=t*z*q((alpha-i+1)/i)
        w=w+t
    return w+I(-1,1)
def sqrt(x):
    return I(isqrt(x.l*S),isqrt(x.u*S)+1)
def distance(x,y):
    z=x-y
    return I(max(0,z.l,-z.u),max(z.u,-z.l))
def gini(sav):
    x=sav+[Z]
    p=[q(i,9) for i in (2,2,2,3)]
    tot=sum((x[i]*p[i] for i in range(4)),Z)
    return sum((p[i]*p[j]*distance(x[i],x[j]) for i in range(4) for j in range(i)),Z)/tot

def stats(mode):
    pref=list(map(F,prefixes[mode]));n=len(pref)
    @lru_cache(None)
    def prices(t):
        if t<n:
            x=box(pref[t],error/2**t if t else F(0))
        else:
            x=box(center[(t+mode)%2],radius+error/2**n)
        w=power(x);R=q(d)+q(r-d)*w/x
        return w,R,sqrt(q(beta)*R)
    @lru_cache(None)
    def plan(t):
        j=max(0,-t)
        P=H=O
        num=q(A0[j])*prices(t+j)[1];den=Z
        path=[]
        for i in range(j,4):
            w,R,G=prices(t+i)
            if i>j:P,H=P*R,H*G
            num=num+w*Y[i]/P
            den=den+H/P
            path.append(H)
        return [u*(num/den) for u in path]
    def flow(t):
        return [plan(t-i)[min(t,i)] for i in range(4)]+[q(3,4)*prices(t)[0]]
    weights=[q(2,9)]*4+[q(1,9)]
    def agg(c):return sum((p*w for p,w in zip(weights,c)),Z)
    def loss(t):return agg([O/u for u in flow(t)])
    c=flow(0);assets=[q(A0[i]*r)+Y[i]-c[i] for i in range(3)]
    # For t >= n+3 every price in all relevant plans lies in a
    # parity-specific interval. Integrate both parity enclosures exactly.
    m=n+3
    L=sum((q(beta**t)*loss(t) for t in range(m)),Z)
    L=L+q(beta**m/(1-beta**2))*(loss(m)+q(beta)*loss(m+1))
    Lstar=agg([q(g**(-i)) for i in range(4)]+[q(4,3)])/q(1-beta)
    gain=Lstar/L-O
    print('Phase',mode,'bounds in units 1e-5: C(0), Gini(1), consumption-equivalent gain, c(0) by state')
    print([tight(x) for x in [agg(c),gini(assets),gain]+c])
    # State-specific losses use 600 backward iterations with a rigorous
    # terminal bound. Future loss flows of each parity stay in the same
    # respective intervals even when the true path is only asymptotic.
    flows=[[O/u for u in flow(t)] for t in range(m+2)]
    def conditional(L):
        end=I(0,max(u.u for f in L for u in f))
        vec=[end/q(1-beta)]*5
        for t in reversed(range(600)):
            X=L[t if t<m else m+(t-m)%2]
            ev=[vec[1],vec[2],vec[3],(vec[0]+vec[4])/q(2),vec[0]]
            vec=[x+q(beta)*v for x,v in zip(X,ev)]
        return vec
    V=conditional(flows)
    Vstar=conditional([[q(g**(-i)) for i in range(4)]+[q(4,3)]]*(m+2))
    ratios=[u/v-O for u,v in zip(Vstar,V)]
    print('State-conditional consumption-equivalent gains in units 1e-5')
    print([tight(x) for x in ratios])
    expected=[[(1915,1916),(-2092,-2090),(1939,1940),(-144,-143),(-2090,-2089)],
              [(-2091,-2090),(1916,1917),(-2136,-2135),(-75,-74),(1914,1915)]]
    assert all(l<=p and q0<=h for (p,q0),(l,h) in zip(map(tight,ratios),expected[mode]))
    return agg(c),gini(assets),gain
if __name__=='__main__':
    lo,hi=stats(0),stats(1)
    print('Initial Gini in units 1e-5',tight(gini(list(map(q,A0[1:4])))))
    print('C ratio in units 1e-5',tight(lo[0]/hi[0]))

    def check(x,l,h):assert x.l>=q(F(l)).u and x.u<=q(F(h)).l
    check(lo[0],'.35283','.35284')
    check(hi[0],'.33594','.33595')
    check(lo[1],'.58910','.58914')
    check(hi[1],'.52068','.52070')
    check(lo[2],'.00112','.00113')
    check(hi[2],'-.00364','-.00363')
    check(gini(list(map(q,A0[1:4]))),'.51134','.51135')
    check(lo[0]/hi[0],'1.05027','1.05029')
    print('PASS. Date-zero consumption, date-one wealth Gini and lifetime welfare.')
