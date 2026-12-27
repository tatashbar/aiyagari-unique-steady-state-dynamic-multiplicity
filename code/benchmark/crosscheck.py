"""Independent tail and area check at curvature two. Supply paths to check.py and the stationary tables directory, then optionally cap, dv and db in thousandths."""
from fractions import Fraction as F
from pathlib import Path
import sys
from importlib.util import spec_from_file_location,module_from_spec
from bisect import bisect_left, bisect_right
if not __debug__:
    raise RuntimeError("assertions required")
file=Path(sys.argv[1]).resolve()
root=Path(sys.argv[2]).resolve()
sys.path.insert(0,str(root))
spec=spec_from_file_location('original',file)
code=module_from_spec(spec)
spec.loader.exec_module(code)
N=10**14
M=10**22
assert code.N==N and code.mass==M
cap,dv,db=map(int,sys.argv[3:] or [238,3,20])
assert cap>=238 and dv>0 and db>0
# Bounds on K/K_stationary from K/K_R and prices, via integer powers.
beta=F(24,25)
lo=(F(103900,100000)-F(92,100))/(1/beta-F(92,100))
hi=(F(103902,100000)-F(92,100))/(1/beta-F(92,100))
assert F(965,1000)**16<lo**25
assert F(128,100)**16*hi**25<F(1000+cap,1000)**16
# Coarse bound for w*ell on the tested v interval. Only the actual corridor matters.
assert F(965,1000)**9 > F(7,8)**25
assert F(1238,1000)**9 < F(5,4)**25
assert 49**2*F(12,14)**2 < (92-49)**2*beta
assert 49**2*F(15,28)**2 < (77-49)**2*beta
assert F(9,1000)*92*F(105,100)<1
for p in (F(1,10),F(9,10)):
    assert (1-p+p*F(3,2)**3)**2 < F(105,100)**2*(1-p+p*F(3,2)**2)**3

def read(name):
    return [list(map(int,line.split())) for line in (root/name).read_text().splitlines()]
def weak_tails(upper,thresholds):
    R=103902 if upper else 103900
    rows=read(f"R2_{R}.txt")
    col=1 if upper else 3
    knots=[]
    saving=[[],[]]
    def add(a,b,k):
        x=(4-k)*a[0]+k*b[0]
        knots.append(x)
        for i in (0,1):
            c=(4-k)*a[col+i]+k*b[col+i]
            saving[i].append(x*R+100000*(4*N*(4+2*i)//5-c))
    for a,b in zip(rows,rows[1:]):
        for k in range(4):
            add(a,b,k)
    add(rows[-1],rows[-1],0)
    assert knots[0]==0 and knots[-1]==4*N*110
    assert all(a<b for a,b in zip(knots,knots[1:]))
    for v in saving:
        assert min(v)>=0 and max(v)<=100000*knots[-1]
        assert all(a<=b for a,b in zip(v,v[1:]))
    q=read("tails2_114.txt" if upper else "tails2_004.txt")
    assert len(q)==len(knots)-1 and all(len(row)==2 for row in q)
    q.append([0,0])
    for j,A in enumerate(knots[:-1]):
        bound=[]
        for i in (0,1):
            z=bisect_left(saving[i],A*100000+1)
            if z==0:
                v=M//2
            elif upper:
                v=q[z-1][i]
            else:
                v=q[min(len(q)-1,z)][i]
            bound.append(v)
        for i in (0,1):
            diff=10*q[j][i]-9*bound[i]-bound[1-i]
            assert (diff if upper else -diff)>0
    # For threshold t>0 use inf of upper strict tails at knots < t,
    # or sup of lower strict tails at knots >= t.
    weak=[]
    for i in (0,1):
        row=[z[i] for z in q]
        if upper:
            p=M//2
            for j,v in enumerate(row):
                p=row[j]=min(p,v)
        else:
            p=0
            for j in reversed(range(len(row))):
                p=row[j]=max(p,row[j])
        assert 0<=min(row)<=max(row)<=M//2
        weak.append([row[bisect_left(knots,4*t)-int(upper)] for t in thresholds])
    return weak
grid=list(range(0,30*N,N*db//1000))+list(range(30*N,110*N,N*db//250))+[110*N]
thresholds=grid[1:-1]
lo=weak_tails(False,thresholds)
hi=weak_tails(True,thresholds)
print('Strict tails and weak threshold comparisons passed.',flush=True)
pr=[code.prices(j*N//1000,min(j+dv,cap)*N//1000) for j in range(-35,cap,dv)]
total=0
for i in (0,1):
    # Calls the primary checker only for the local quadratic bounds.
    costs=[code.attempt(a,b,i,pr) for a,b in zip(grid,grid[1:])]
    assert all(isinstance(c,int) and c>=0 for c in costs)
    # Signed sum of step increments, with no quantile pairing.
    s=M//2*costs[0]
    for L,H,a,b in zip(lo[i],hi[i],costs,costs[1:]):
        assert 0<=L<=H<=M//2
        s+=max(L*(b-a),H*(b-a))
    print('State',i,'signed increment bound',s,'/',N*M,'~',s/(N*M),flush=True)
    total+=s
assert 0<=total<N*M
print('PASS. Total bound',total,'/',N*M,'~',total/(N*M))
