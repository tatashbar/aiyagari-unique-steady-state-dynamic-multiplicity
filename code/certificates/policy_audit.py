"""Independent fiscal check using future-value accumulation, integer square
roots and the original cycle and interval classes. Run alongside cycle.py.
Date-zero transfers vanish after that date. No terminal truncation.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from params import a,d,r,beta,A0,y,s
from unique import I,J,q,S,Z,O
from cycle import center,B,excess
if not __debug__: raise RuntimeError('Run with assertions enabled')

base=[
'1 .854471732652557 1.152431992166448 .855688850495267 1.152460707093066 .855688592731868 1.152460709725423 .855688592808221',
'1 1.154264843899727 .855709759577995 1.152460259544672 .855688594789495 1.152460709830111 .855688592806219 1.152460709722661']
taxed=[
'1 .856337978712214 1.152412221072774 .85568337094977 1.152460828482177 .855688592851761 1.152460709683627 .855688592808731',
'1 1.156672968410732 .855697103576503 1.152453208046603 .855688660739424 1.152460709886919 .855688592780956 1.152460709723342']
m=[F(k,9) for k in (2,2,2,2,1)]
tau=[-max(F(0),u-F('.56'))/50 for u in y+[F('.75')]]
tau[1]-=sum(p*t for p,t in zip(m,tau))/m[1]
assert tau==list(map(F,['-.0102','.0121','0','0','-.0038']))
assert not sum(p*t for p,t in zip(m,tau))
def mag(x):return F(max(abs(x.l),abs(x.u)),S)
# The cycle fixed point lies within first displacement divided by 1-.01.
e0=excess(0,0)
radius=F(1,10**16)
for row in B:
    assert mag(sum((q(u)*v.v for u,v in zip(row,e0)),Z)) < radius*F(99,100)
def report(x,h=10**9):return (x.l*h//S,-((-x.u*h)//S))
def sqrt(x):
    w=I(isqrt(x.v.l*S),isqrt(x.v.u*S)+1)
    return J(w,x.d/(q(2)*w))
def wage(x):
    z=x.v-O
    assert mag(z)<=F(1,5) and F(1,5)**37*F(5,4)<F(1,S) and 0<a<1
    # Horner evaluation of binomial series with uniform remainder.
    w=O
    for j in range(36,0,-1):
        w=O+z*q((a-j+1)/j)*w
    w=w+I(-1,1)
    return J(w,q(a)*w*x.d/x.v)
def run(mode,policy):
    p=list(map(F,(taxed if policy else base)[mode].split()))
    eps=F(1,10**11)
    n=len(p)
    def net(t,i):
        return J(q(tau[i] if policy and t==0 else 0))
    @lru_cache(None)
    def prices(t,k):
        # k=None is center. k=-1 is full interval with no derivative.
        mid=p[t] if t<n else center[(t+mode)%2]
        en=(radius if t>=n else 0)+(eps/2**min(t,n) if t and k!=None else 0)
        x=J(I(q(mid-en).l,q(mid+en).u),q(int(t==k)))
        W=wage(x)
        R=J(q(d))+J(q(r-d))*W/x
        G=sqrt(J(q(beta))*R)
        assert R.v.u<q(3,100).l and G.v.u<q(17,100).l
        assert W.v.l>q(99,100).u and W.v.u<q(101,100).l
        return x,W,R,G
    @lru_cache(None)
    def cohort(t,k):
        # Start date t, possibly pre-existing at date zero.
        j=max(0,-t)
        U,H,V=J(q(A0[j])),J(O),J(Z)
        rows=[]
        for i in range(j,4):
            now=t+i
            x,W,R,G=prices(now,k)
            if i>j:H=G*H
            # Outgoing wealth U-V*C for unknown starting consumption C.
            U=R*U+W*J(q(y[i]))+net(now,i)
            V=R*V+H
            rows.append((now,U,V,H))
        C=U/V
        if not j:assert C.v.l>q(8,10).u
        assert (C*H).v.u<q(2,100).l
        save={};cons={}
        for date,u,v,h in rows:
            cons[date]=(h*C).v
            assert cons[date].l>0
            if date<t+3:
                save[date+1]=u-v*C
                assert save[date+1].v.l>q(5,1000).u and save[date+1].v.u<q(2,10).l
        return save,cons
    def market(t,k):
        return sum((cohort(i,k)[0][t] for i in range(t-3,t)),J(q(-s))*prices(t,k)[0])
    delta=max(mag(market(t,None).v)*2**t/eps for t in range(1,n+3))
    lip=max(sum(mag(q(int(t==k))+market(t,k).d)*F(2)**(t-k)
                for k in range(max(1,t-3),t+3)) for t in range(1,n+5))
    print('AB'[mode],'tax' if policy else 'base','shift,lip upper bounds in 1e-6:',
          int(delta*10**6)+1,int(lip*10**6)+1)
    assert delta<F(49,1000) and lip<F(609,1000)
    def loss(t):
        v=[cohort(t-i,-1)[1][t] for i in range(4)]
        v.append((prices(t,-1)[1]*J(q(3,4))+net(t,4)).v)
        assert v[4].l>q(7,10).u and v[4].u<q(8,10).l
        return sum((q(pi)/c for pi,c in zip(m,v)),Z)
    h=n+3
    L=sum((q(beta**t)*loss(t) for t in range(h)),Z)
    L=L+q(beta**h/(1-beta**2))*(loss(h)+q(beta)*loss(h+1))
    print('L in 1e-9:',report(L))
    return L
for mode in [0,1]:
    C=run(mode,False)
    D=run(mode,True)
    print('Welfare change in 1e-9:',report(C-D))
    assert (C-D).l>0 if not mode else (C-D).u<0
    lower,upper=[(37355977,37355990),(-50212341,-50212329)][mode]
    lo,hi=report(C-D)
    assert lower<=lo<=hi<=upper
    print('Consumption-equivalent change in units of 1e-6 percent:',report(C/D-O,10**8))
print('PASS: opposite signs of infinite-horizon welfare effects.')
