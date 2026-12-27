"""Upper tail bound for incoming rival wealth, benchmark only.
Run after moments.py. Optional --generate mode uses scipy to find
an integer witness. Verification uses integer comparisons only.
"""
from pathlib import Path
from bisect import bisect_left
import sys
if not __debug__: raise RuntimeError('enable assertions')
root=Path(__file__).resolve().parent
Q=10**14
D=10**12
def read(s):
    t,f=s.split('.')
    assert len(f)==14 and t.isdigit() and f.isdigit()
    return int(t+f)
rows=[tuple(map(read,l.split())) for l in (root/'R104049.txt').read_text().splitlines()]
rows=[r for r in rows if r[0]<=140*Q]
# Compute the comparator wealth transitions on refined knots,
# scaled by 4Q so quarter points are exact integers.
orig=[]
for x,lo,hi,*_ in rows:
    assert x%100000==0
    orig.append((x,104049*(x//100000)+4*Q//5-lo,104049*(x//100000)+6*Q//5-hi))
refined=[tuple(4*v for v in orig[0])]
for a,b in zip(orig,orig[1:]):
    for j in (range(1,5) if b[0]>5*Q else (4,)):
        refined.append(tuple((4-j)*s+j*t for s,t in zip(a,b)))
A,L,H=zip(*refined)
n=len(A)
assert A[0]==0 and A[-1]==4*Q*140
for t in [A,L,H]:
    assert t[0]>=0 and t[-1]<=A[-1]
    assert all(x<=y for x,y in zip(t,t[1:]))
T=[[bisect_left(A,x) for x in t] for t in (L,H)]
f=[int(5*x >= 199*4*Q) for x in A]
path=root/'tail.txt'
if '--generate' in sys.argv:
    import numpy as np
    from scipy.sparse import coo_matrix,eye
    from scipy.sparse.linalg import spsolve
    rows=[];cols=[];vals=[]
    for i in (0,1):
        for j in (0,1):
            rows.extend(i*n+np.arange(n))
            cols.extend(j*n+np.array(T[i]))
            vals.extend([.9 if i==j else .1]*n)
    M=coo_matrix((vals,(rows,cols)),shape=(2*n,2*n)).tocsr()
    B=(eye(2*n)-M).tolil()
    B[:,0]=1
    z=spsolve(B.tocsc(), np.array(f*2,dtype=float))
    z[0]=0
    path.write_text(''.join('%d %d\n'%(round(x*D),round(y*D)) for x,y in zip(z[:n],z[n:])))
V=list(zip(*[list(map(int,r.split())) for r in path.read_text().splitlines()]))
assert len(V)==2 and len(V[0])==n
worst=max(10*(D*f[j]-V[i][j])+9*V[i][k]+V[1-i][k]
          for i in (0,1) for j,k in enumerate(T[i]))
print('Tail states',2*n,'maximum residual numerator',worst,'over',10*D)
assert worst*10**9 < 105*10*D
assert 96*104049 < 9989*1000
assert 140*9989**6000*5 < 10000**6000
assert 142**9 * 100**16 < 114**25
assert 96*(114*12-700) < 68000 # beta*(1.14*1.2-.7)<.68
assert (140+6000*68//100)*105*2000<10**9
assert 142*9*100000<7*16*12044*100
print('PASS: rival wealth on stationary tail above 40 is below 1/2000')
