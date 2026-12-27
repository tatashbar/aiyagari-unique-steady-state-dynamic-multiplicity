"""Exact arithmetic for gradual revelation of a signed twenty-site process."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions")

# Price slack bound. Let x = 1 - beta R_L and S=beta Q/(1-beta+beta delta).
# Use -log(1-x) <= x+x^2/(2(1-x)), cancel (1-beta)*S before bounding.
from itertools import product
def cells(a,b,n):
    return [(a+(b-a)*i/n,a+(b-a)*(i+1)/n) for i in range(n)]
m = F('.37')
for (q,Q),(b,B),(d,D) in product(cells(F(1,3),F(2,3),20),cells(F('.94'),F('.99'),20),cells(F('.04'),F('.12'),20)):
    x = 1-b+b*m*D/(q+m)
    S = B*Q/(1-B+B*d)
    t = B*D/(1-B+B*D)
    assert 0<x<1
    assert b-B*Q*m/(Q+m)*t-F('.9')*x-(S+F('.9'))*x*x/(2*(1-x)) > F('.674')
assert F('.674')-5*F('.1345') == F('.0015')
print("PASS price slack > .0015")

# Index i has raw height h[i]/1000, probability p[i] of moving one step.
def check(h, probs, imin, irms, sup, clow, chigh):
    p = [F(x,1000) for x in probs]
    a = F(1,4000)
    n = len(p)
    assert n == len(h) == 20 and all(0 < w < 1 for w in p)
    pi = [1/(w*sum(1/t for t in p)) for w in p]
    hbar = sum(w*t for w,t in zip(pi,h))
    z = [((t-hbar)/1000+s*a) for t in h for s in (-1,1)]
    mass = [pi[i//2]/2 for i in range(2*n)]
    edges = [(i, 2*((i//2+j)%n)+b, w/2) for i in range(2*n)
             for j,w in enumerate([1-p[i//2],p[i//2]]) for b in (0,1)]
    assert sum(mass) == 1
    assert all(sum(mass[i]*w for i,j,w in edges if j==k)==mass[k] for k in range(2*n))
    assert sum(w*x for w,x in zip(mass,z))==0
    assert sum(w*x*x for w,x in zip(mass,z))<F('.55')**2
    Rmin, Rmax = 1/F('.99'), 1/F('.94')
    assert max(map(abs,z)) < F('.872')
    assert F('8.2')*Rmax*(Rmax-1)*F('.872') < F('.486')
    assert max(z[j]-z[i] for i,j,w in edges) <= F('.1345')
    def income(i,j,r):
        return 1+z[j]-r*z[i]
    for r in (Rmin,Rmax):
        assert all(F('.639')<income(i,j,r)<F('1.20') for i,j,w in edges)
        assert sum(mass[i]*w*(income(i,j,r)-1)**2 for i,j,w in edges)<F('.172')**2
    innov = [a**2+p[i]*(1-p[i])*F(h[(i+1)%n]-h[i],1000)**2 for i in range(n)]
    assert min(innov)>F(imin)**2
    assert sum(w*v for w,v in zip(pi,innov))>F(irms)**2
    print(f"PASS support, second moments, reset, minimum innovation > {imin}, RMS > {irms}")
    
    # Check log moments on a mesh and control deviations from linear interpolation.
    def logcenter(x):
        v=(x-1)/(x+1)
        assert abs(v)<F('.23')
        return F((2*sum(v**k/k for k in range(1,18,2))*10**12)//1,10**12)
    assert 2*F('.23')**19/(19*(1-F('.23')**2))<F('1e-12')
    assert F('.872')/F('.639')<F('1.4')
    # |log level|<1, |first derivative|<1.4, |second derivative|<2.
    assert 2*(2+F('1.4')**2)<8
    segments = 32
    err = ((Rmax-Rmin)/segments)**2+F('5e-12')
    assert err < F('.000003')
    for k in range(segments+1):
        r=Rmin+(Rmax-Rmin)*k/segments
        u=[0]*(2*n)
        rows=[]
        for i,j,w in edges:
            f=logcenter(income(i,j,r))
            u[i]+=w*f
            rows.append((j,mass[i]*w,f))
        avg=sum(w*f for j,w,f in rows)
        var=sum(w*f*f for j,w,f in rows)-avg**2
        cov=sum(w*f*u[j] for j,w,f in rows)-avg**2
        assert F('.18')**2 < var-err and var+err < F(sup)**2
        assert F(clow)*(var+err)<cov-err and cov+err<F(chigh)*(var-err)
    print(f"PASS log SD in (.18,{sup}), log autocorrelation in ({clow},{chigh})")

check([0] + [121 + 134*i for i in range(13)] + [1608,1376,1061,714,392,146],
      [551] + [720]*12 + [560,927,962,969,963,936,784],
      '.06006','.06019','.19','.801','.809')

check([0,111,245,379,513,647,779,908,1039,1173,1307,1441,1575,1702,1590,1364,1055,714,393,145],
      [510]+[779]*4+[770,755,763]+[779]*4+[740,541,936,966,973,969,947,820],
      '.05527','.05560','.191','.821','.828')
