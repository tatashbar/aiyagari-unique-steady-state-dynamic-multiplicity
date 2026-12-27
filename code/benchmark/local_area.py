"""Independent strict-tail recursion and quantile integration for local.py.
Pass path to benchmark directory as the only argument. Uses local.py to
compute the local interval costs, replacing the entire area calculation."""
import sys
from pathlib import Path
from fractions import Fraction
from bisect import bisect_right
if not __debug__:
    raise RuntimeError("run with assertions")
folder=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(folder))
import law,local
N=10**14
D=10**22
assert local.N==N
ranges={3:(103733,103736),4:(103552,103555),5:(103360,103364)}
def rows(name):
    return [list(map(int,z.split())) for z in (folder/name).read_text().splitlines()]
from functools import lru_cache
@lru_cache(None)
def verify(g,upper):
    R=ranges[g][upper]
    knots=rows(f'R{g}_{R}.txt')
    raw=rows(f'q{g}_{upper}.txt')
    x=[0]
    while x[-1]<knots[-1][0]:
        a=x[-1]
        z=4000 if a<15*N else 2000 if a<25*N else 1000 if a<40*N else 100 if a<55*N else 20
        x.append(a+N//z)
    assert x[-1]==knots[-1][0] and len(raw)+1==len(x)
    q=raw+[[0,0]]
    k=0
    out=[[],[]]
    for a in x:
        while knots[k+1][0]<a:
            k+=1
        l,r=knots[k:k+2]
        assert l[0]<=a<=r[0] and a%100000==0
        for i in (0,1):
            col=3-2*upper+i
            c=l[col]*(r[0]-a)+r[col]*(a-l[0])
            w=r[0]-l[0]
            s=(a*R//100000+N*(4+2*i)//5)*w-c
            out[i].append((s+(w-1)*upper)//w)
    for o in out:
        assert 0<=o[0]<=o[-1]<=x[-1] and sorted(o)==o
    idx=[0,0]
    for j,a in enumerate(x[:-1]):
        link=[]
        for i in (0,1):
            while idx[i]<len(x) and out[i][idx[i]]<=a:
                idx[i]+=1
            if idx[i]==0:
                link.append(D//2)
            else:
                link.append(q[min(len(x)-1,idx[i]-upper)][i])
        for i in (0,1):
            gap=10*q[j][i]-9*link[i]-link[1-i]
            assert (gap if upper else -gap)>0
    # Place the strict upper tail at the indicated knot, and use the
    # next strict lower tail for the lower law between knots.
    measures=[]
    for i in (0,1):
        v=[t[i] for t in q]
        if upper:
            w=D//2
            for j,t in enumerate(v):
                w=v[j]=min(w,t)
        else:
            w=0
            for j in range(len(v)-1,-1,-1):
                w=v[j]=max(w,v[j])
            v=v[1:]+[0]
        assert v[-1]==0
        masses=[]
        prev=D//2
        for a,t in zip(x,v):
            assert 0<=t<=prev
            if t<prev:
                masses.append((a,prev-t))
            prev=t
        measures.append(masses)
    return measures
def area(g,edges,cost):
    L=verify(g,0)
    U=verify(g,1)
    m=100000+3*(ranges[g][1]-ranges[g][0])
    total=0
    n=len(edges)-2
    for i in (0,1):
        boundaries={D//2}
        for points in (L[i],U[i]):
            z=0
            for _,mass in points:
                z+=mass
                boundaries.add(z)
            assert z==D//2
        c=0
        il=iu=0
        lo=L[i][il][1]
        hi=U[i][iu][1]
        for z in sorted(boundaries):
            while lo<z:
                il+=1
                lo+=L[i][il][1]
            while hi<z:
                iu+=1
                hi+=U[i][iu][1]
            a=L[i][il][0]*100000//m
            b=U[i][iu][0]*m//100000
            assert 0<=a<=b
            p=min(n,bisect_right(edges,a)-1)
            q=min(n,bisect_right(edges,b)-1)
            total+=max(cost[i][p:q+1])*(z-c)
            c=z
    print("quantile area",g,total,"/",D*N,"<",1,flush=True)
    assert total<D*N
    return Fraction(total,D)
if __name__=='__main__':
    law.majorize=area
    for g in ranges:
        local.run(g)
