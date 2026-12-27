"""For each phase interpolate linearly between the two path centers. The
weighted tube radius is 1/2000. Check the center residual by the mean value
theorem, evaluating the midpoint and differentiating over [0,1]."""
from policy_audit import *
def branch(mode):
    p=list(map(F,base[mode].split()))
    direction=[F(t)-x for x,t in zip(p,taxed[mode].split())]
    n=len(p)
    eps=F(1,2000)
    # k=-2 is derivative of the interpolating center with respect to
    # policy intensity. k=None is intensity one half, no derivative.
    def net(t,i,k):
        if t:return J(Z)
        return J(q(tau[i]))*J(q(1,2) if k==None else I(0,S),q(int(k==-2)))
    @lru_cache(None)
    def prices(t,k):
        slope=direction[t] if t<n else F(0)
        mid=p[t]+slope/2 if t<n else center[(t+mode)%2]
        en=(radius if t>=n else 0)+(eps/2**min(t,n) if t and k not in (None,-2) else 0)
        if k!=None:en+=abs(slope)/2
        x=J(I(q(mid-en).l,q(mid+en).u),q(slope if k==-2 else int(t==k)))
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
            cons[date]=(h*C).v
            assert cons[date].l>0
            if date<t+3:
                save[date+1]=u-v*C
                assert save[date+1].v.l>q(1,1000).u and save[date+1].v.u<q(2,10).l
        return save,cons
    def market(t,k):
        return sum((cohort(i,k)[0][t] for i in range(t-3,t)),J(q(-s))*prices(t,k)[0])

    delta=max((mag(market(t,None).v)+mag(market(t,-2).d)/2)*2**t/eps for t in range(1,n+3))
    lip=max(sum(mag(q(int(t==k))+market(t,k).d)*F(2)**(t-k)
                for k in range(max(1,t-3),t+3)) for t in range(1,n+5))

    print('Phase',mode,'branch shift and lip in 1e-6, upper bounds',int(delta*10**6)+1,int(lip*10**6)+1)
    assert delta<F(15,1000) and lip<F(612,1000)
for mode in [0,1]:branch(mode)
