"""Exact infinite-path check. Coordinates x[0]=1, x[n]=K[n]/K*.
Uses interval automatic differentiation from unique.py and cycle.py.
"""
from cycle import I,J,q,S,Y,O,Z,F,mag,power,a,b,s,center,radius
from functools import lru_cache
from params import A0
from cycle import prices as factors
prefixes=[
 ['1','.854471732652557','1.152431992166448','.855688850495267','1.152460707093066','.855688592731868','1.152460709725423','.855688592808221'],
 ['1','1.154264843899727','.855709759577995','1.152460259544672','.855688594789495','1.152460709830111','.855688592806219','1.152460709722661']]
r=F(1,10**6)
def box(x,w):return I(q(x-w).l,q(x+w).u)
def check(mode):
    p=list(map(F,prefixes[mode])); N=len(p)
    @lru_cache(None)
    def prices(t,k,cols):
        x=J(box(p[t] if t<N else center[(t+mode)%2],
             (0 if t<N else radius)+(r/2**min(t,N) if cols and t else 0)),q(int(t==k)))
        W,R,G=factors(x)
        return x,W,R,G
    @lru_cache(None)
    def spell(t,k,cols):
        j=max(0,-t)
        A=J(q(A0[j]))
        P=H=J(O); numerator=A*prices(t+j,k,cols)[2]; den=J(Z)
        steps=[]
        for i in range(j,4):
            x,W,R,G=prices(t+i,k,cols)
            if i>j:P,H=P*R,H*G
            y=W*J(Y[i])
            numerator=numerator+y/P; den=den+H/P
            steps.append((y,R,H))
        c=numerator/den
        assert c.v.l>0 and (c*H).v.u<q(2,100).l
        if not j:assert c.v.l>q(8,10).u
        saved=[]
        for y,R,h in steps[:-1]:
            A=A*R+y-c*h
            assert A.v.l>q(15,1000).u and A.v.u<q(2,10).l
            saved.append(A)
        return saved
    def market(n,k=None):
        cols=k!=None
        E=J(q(-s))*prices(n,k,cols)[0]
        for t in range(n-3,n):
            E=E+spell(t,k,cols)[n-1-max(0,t)]
        return E
    # n >= N+3 has a periodic center and stencil, with two parities.
    shifts=[]; lips=[]
    for n in range(1,N+5):
        if n<N+3:shifts.append(mag(market(n).v)*2**n/r)
        lip=0
        for k in range(max(n-3,1),n+3):
            val=market(n,k).d
            lip+=mag(q(int(n==k))+val)*F(2)**(n-k)
        lips.append(lip)
    print('Phase',mode,'shift/r <',int(max(shifts)*1000000+1),'/10^6, Lipschitz <',int(max(lips)*1000000+1),'/10^6')
    assert max(shifts)<F(9,1000) and max(lips)<F(61,100)
check(0)
check(1)
print('PASS. Both transitions to opposite phases from the stationary law.')
