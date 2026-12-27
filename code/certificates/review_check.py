"""Independent rational calculation by direct linear system for each cohort and date shock."""
from fractions import Fraction as F
from itertools import permutations
if not __debug__: raise RuntimeError('Enable Python assertions')
R=F(3,128)
g=F(3,20)
assert g*g==R*F(24,25)
d=F(1,1000)
C=[g**h for h in range(4)]
a=list(map(F,['0','.07','.041','.14256','0']))
Y=[C[h]+a[h+1]-R*a[h] for h in range(4)]
S=sum(a)
assert min(Y)>0
alpha=(R-d)*S/(sum(Y)+F(3,8)+(R-d)*S)
Rp=(R-d)*(alpha-1)
def solve(A):
    n=len(A)
    for j in range(n):
        i=next(i for i in range(j,n) if A[i][j])
        A[i],A[j]=A[j],A[i]
        A[j]=[F(x,A[j][j]) for x in A[j]]
        for k in range(n):
            if k!=j: A[k]=[x-A[k][j]*y for x,y in zip(A[k],A[j])]
    return [r[-1] for r in A]
def matrix(b):
    # Clearing at dates 1,2,3. Each entering cohort indexed by nominal date of state 0.
    M=[[-S*int(j==h) for j in range(6)] for h in (1,2,3)]
    for t in range(-2,3):
        h0=max(-t,0)
        n=4-h0
        for j in range(6):
            # Unknown consumption changes first, then interior saving changes.
            T=[]
            for k in range(n):
                h=h0+k
                row=[0]*(2*n)
                row[k]=1
                if k: row[n+k-1]=-R
                if k<n-1: row[n+k]=1
                row[-1]=(Rp*a[h]+alpha*Y[h])*int(t+h==j)
                T.append(row)
                if k:
                    row=[0]*(2*n)
                    row[k],row[k-1]=1,-g
                    row[-1]=b*Rp*C[h]/R*int(t+h==j)
                    T.append(row)
            for k,ds in enumerate(solve(T)[n:]):
                date=t+h0+k+1
                if date<=3: M[date-1][j]+=ds
    for j,row in enumerate(M,1):
        assert row[j] < -F(78,100)
        assert sum(abs(v)*F(1,2)**(i-j) for i,v in enumerate(row) if i!=j)<F(32,100)
    return M
def val(a,z): return sum(v*z**j for j,v in enumerate(a))
T=matrix(F(1,2))
p=T[2]
assert [w/p[-1] for w in p]==[
    F(18313371,4620034998272),F(-4776662313,11550087495680),
    F(-7661336109927,288752187392000),F(-209798493598766857,103662035273728000),
    F(-270855322523,270705175680),F(1)]
Gamma=(g**3*Rp/(2*R)-Rp*a[3]-alpha*Y[3])/S
assert Gamma==F(151848684483,24398306449408)
assert -(g+R)/Gamma==F(-7052635458032,253081140805)
assert val(p,-1)<0<val(p,-F(99,100))
assert val(p,F(201,100))<0<val(p,F(202,100))
# Last row consists of coefficients 1..4 in p(z)/(z-u).
D=[F(0)]*4
for pi in permutations(range(4)):
    sign=(-1)**sum(pi[i]>pi[j] for i in range(4) for j in range(i+1,4))
    for i in range(3): sign*=T[i][2+pi[i]]
    for h in range(4-pi[3]): D[h]+=sign*p[pi[3]+2+h]
assert D[0]==0 and max(D[1:])<0
print('PASS: direct linear solves, weighted dominance, characteristic signs and boundary determinant.')
print('Boundary determinant, constant first:',*[str(v) for v in D])
