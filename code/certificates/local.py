"""Independent exact local verification. Run with Python 3, assertions enabled."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Re-run with assertions enabled.")


a = [0,Q('.07'),Q('.041'),Q('.14256'),0]
k = sum(a)
R = Q(3,128)
g = Q(3,20)
D = Q(1,1000)
b = Q(1,2)
Y = [g**i+a[i+1]-R*a[i] for i in range(4)]
alpha = (R-D)*k/((R-D)*k+sum(Y)+Q(3,8))
assert g**2 == R*Q(24,25)
assert (R-D)*k*(1-alpha) == alpha*(sum(Y)+Q(3,8))
assert all(a[i+1] == R*a[i]+Y[i]-g**i for i in range(4))

# Capital units are the sum of the assets in the four core states.
# Differentiated income functions R(K)*a[i]+w(K)*Y[i] at fixed wealth.
v = [(alpha*y+(alpha-1)*(R-D)*A)/k for y,A in zip(Y,a)]
q = b*(alpha-1)*(R-D)/(R*k)   # derivative of log Euler growth

def step(ds,dc0):
    """Linearized state map and terminal residual, prior to eliminating c0."""
    dA = [0]+ds[:3]
    dc = [dc0]+ds[3:]
    dK = sum(dA)
    da = [R*dA[i]+v[i]*dK-dc[i] for i in range(3)]
    dk = sum(da)
    c = [g*dc[i]+g**(i+1)*q*dk for i in range(3)]
    terminal = c[2]-R*da[2]-v[3]*dk
    return da+c[:2], terminal

z = step([0]*5,1)[1]
assert z == Q(-151848684483,24398306449408)
columns = []
for j in range(5):
    ds = [int(i==j) for i in range(5)]
    dc0 = -step(ds,0)[1]/z
    col, err = step(ds,dc0)
    assert err == 0
    columns.append(col)
J = list(zip(*columns))
assert [sum(c[:3]) for c in columns[3:]] == [0,Q(-7052635458032,253081140805)]

def det(M):
    if len(M)==1:
        return M[0][0]
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in M[1:]])
               for i,x in enumerate(M[0]))

p = [Q(18313371,4620034998272),
     Q(-4776662313,11550087495680),
     Q(-7661336109927,288752187392000),
     Q(-209798493598766857,103662035273728000),
     Q(-270855322523,270705175680),
     Q(1,1)]
h = [Q(-23364147,72188046848),
     Q(-10282618081,225587646400),
     Q(-2560231963897601,485915790345600),
     Q(1,1)]
def value(poly,x):
    return sum(c*x**i for i,c in enumerate(poly))

# Establish polynomial identities by interpolation at 6 distinct integers.
for x in range(6):
    M = [[x*(i==j)-J[i][j] for j in range(5)] for i in range(5)]
    assert det(M) == value(p,x)
    # adjugate row 1, column 4 equals cofactor row 4, column 1.
    assert -det([M[i][1:] for i in (0,1,2,4)]) == value(h,x)

# Rouche gives 3 roots in |x|<1/4. The other two are isolated by signs.
r = Q(1,4)
assert abs(p[3])*r**3 > sum(abs(c)*r**i for i,c in enumerate(p) if i!=3)
assert value(p,-1)<0<value(p,Q(-19,20))
assert value(p,2)<0<value(p,Q(21,10))
assert p[0] != 0
# h(x)<0 for x in [2,2.1], hence the unstable left eigenvector has nonzero
# c1 coordinate. Combined with the K' derivatives, this proves full rank.
assert h[0]<0 and h[1]<0 and h[2] < -Q(21,10) and h[3]==1
print("PASS. Regular forward map and invertible Jacobian.")
print("PASS. Four stable eigenvalues and one simple unstable eigenvalue.")
print("PASS. Initial assets and next capital parametrize the stable manifold.")
