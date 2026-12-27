"""Contraction certificate for the limiting cycle. Uses unique.py's interval arithmetic."""
from unique import I, J, q, S, Y, O, Z
from fractions import Fraction as F
if not __debug__: raise RuntimeError("run without -O")
def mag(x): return F(max(abs(x.l),abs(x.u)),S)
from params import a, d, r as Rstar, beta, s
b=F(1,2)
def power(x,b):
    # |binom(b,n)| <= 1 for |b|<=1. Tail after term 36 is <10^-24.
    z=x.v-O
    assert abs(b)<=1 and mag(z)<=F(1,5)
    assert F(1,5)**37/(1-F(1,5))<F(1,S)
    c=v=O
    for i in range(1,37):
        c=c*z*q((b-i+1)/i)
        v=v+c
    v=v+I(-1,1)
    return J(v,x.d*q(b)*v/x.v)
def prices(x):
    w=power(x,a)
    rr=J(q(d))+J(q(Rstar-d))*w/x
    gg=J(q(F(3,20)))*power(rr/J(q(Rstar)),b)
    assert w.v.l>q(99,100).u and w.v.u<q(101,100).l
    assert rr.v.l>0 and rr.v.u<q(3,100).l and gg.v.l>0 and gg.v.u<q(17,100).l
    return w,rr,gg
center=[F('1.1524607097226365427217'),F('.8556885928082318018609')]
radius=F(1,10**12)
B=[[F('-235.3828'),F('238.0210')],[F('209.6837'),F('-214.3779')]]
assert B[0][0]*B[1][1]!=B[0][1]*B[1][0]
def excess(rad,col):
    X=[J(I(q(x-rad).l,q(x+rad).u),q(int(i==col))) for i,x in enumerate(center)]
    W,R,G=zip(*(prices(x) for x in X))
    E=[x*J(q(-s)) for x in X]
    for t in range(2):
        phases=[t,1-t,t,1-t]; P=[J(O)]; H=[J(O)]
        for j in phases[1:]:
            P.append(P[-1]*R[j]); H.append(H[-1]*G[j])
        c0=sum((J(Y[i])*W[j]/P[i] for i,j in enumerate(phases)),J(Z))/sum((H[i]/P[i] for i in range(4)),J(Z))
        assert c0.v.l>q(8,10).u and (c0*H[3]).v.u<q(2,100).l
        A=J(Z)
        for i,j in enumerate(phases[:-1]):
            A=A*R[j]+J(Y[i])*W[j]-c0*H[i]
            assert A.v.l>q(15,1000).u and A.v.u<q(2,10).l
            E[1-j]=E[1-j]+A
    return E
E=excess(0,0); columns=[excess(radius,j) for j in range(2)]
for i in range(2):
    shift=mag(sum((q(B[i][k])*E[k].v for k in range(2)),Z))
    lip=sum(mag(q(int(i==j))-sum((q(B[i][k])*columns[j][k].d for k in range(2)),Z)) for j in range(2))
    print("row",i,"shift bound",shift,"row sum bound",lip)
    assert shift<radius/100 and lip<F(1,100)
assert (center[0]-radius)/(center[1]+radius)>F('1.34682')
assert (center[0]+radius)/(center[1]-radius)<F('1.34683')
print("PASS: strict self-map and contraction, feasible interior spells, ratio in (1.34682,1.34683)")
