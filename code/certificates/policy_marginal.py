"""Uniform signs of the marginal ex ante welfare effect along each branch.
Intensity u in [0,1] multiplies the full transfer vector. The tax is .02u.
The recentered operator is uniformly contracting with modulus <.612.
Its center displacement is <.015/2000, so the true recentered solution
has weighted norm less than (.015/2000)/.388 < 1/50000.
"""
from policy_branch import *
assert F(15,1000*2000)/F(388,1000)<F(1,50000)
def derivative(mode,num,den):
    p=list(map(F,base[mode].split()))
    direction=[F(t)-x for x,t in zip(p,taxed[mode].split())]
    n=len(p)
    eps=F(1,50000)
    level=F(2*num+1,2*den)
    rad=F(1,2*den)
    # k is the weighted radius around the interpolating center slope.
    def net(t,i,k):
        if t:return J(Z)
        return J(q(tau[i]))*J(I(q(level-rad).l,q(level+rad).u),O)
    @lru_cache(None)
    def prices(t,k):
        slope=direction[t] if t<n else F(0)
        mid=p[t]+slope*level if t<n else center[(t+mode)%2]
        en=(radius if t>=n else 0)+(eps/2**min(t,n) if t else 0)
        en+=abs(slope)*rad
        u=k/2**min(t,n) if t else F(0)
        x=J(I(q(mid-en).l,q(mid+en).u),I(q(slope-u).l,q(slope+u).u))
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
            U=R*U+W*J(q(y[i]))+net(now,i,k)
            V=R*V+H
            rows.append((now,U,V,H))
        C=U/V
        if not j:assert C.v.l>q(8,10).u
        assert (C*H).v.u<q(2,100).l
        save={};cons={}
        for date,u,v,h in rows:
            cons[date]=(h*C)
            assert cons[date].v.l>0
            if date<t+3:
                save[date+1]=u-v*C
                assert save[date+1].v.l>q(1,1000).u and save[date+1].v.u<q(2,10).l
        return save,cons
    def market(t,k):
        return sum((cohort(i,k)[0][t] for i in range(t-3,t)),J(q(-s))*prices(t,k)[0])


    # At the true equilibrium, differentiate the market gap along the
    # known center slope (including the explicit transfer). All rows
    # t>=n+3 give zero because every relevant center slope vanishes.
    # The inverse linearized market has norm <=1/(1-.612) by Neumann.
    err=max(mag(market(t,F(0)).d)*2**t for t in range(1,n+3))/F(388,1000)
    def dloss(t):
        v=[cohort(t-i,err)[1][t] for i in range(4)]
        v.append(prices(t,err)[1]*J(q(3,4))+net(t,4,err))
        return sum(((J(q(pi))/c).d for pi,c in zip(m,v)),Z)
    h=n+3
    dL=sum((q(beta**t)*dloss(t) for t in range(h)),Z)
    dL=dL+q(beta**h/(1-beta**2))*(dloss(h)+q(beta)*dloss(h+1))
    return Z-dL,err

for mode in [0,1]:
    value,err=derivative(mode,0,1)
    assert err<F(4,100000)
    lo,hi=[(22,53),(-62,-39)][mode]
    assert q(lo,1000).u<value.l and value.u<q(hi,1000).l
    print('Phase','AB'[mode],'uniform welfare derivative bounds in 1e-9',report(value))
print('PASS: strict opposite welfare monotonicity along both branches.')
