"""Check the two site arrays directly from the LaTeX tables and bound the .9 reset pivot.
The optional argument is the path of the LaTeX source; the default is the file in paper/. No imports from the main verifier.
"""
from fractions import Fraction as F
from pathlib import Path
from sys import argv
from itertools import product

if not __debug__:
    raise RuntimeError("enable assertions")
paper = Path(argv[1] if len(argv)>1 else Path(__file__).resolve().parents[2] / 'paper' / 'a_unique_steady_state_does_not_determine_the_future.tex').read_text(encoding='utf-8')
start = paper.index(r'\label{prop:site14}')
rows = paper[start:].split(r'\end{tabular}')[0].splitlines()
def row(what, i):
    entries = [int(v) for r in rows if r.startswith('$'+what+'$ ('+i+')') for v in r.rstrip('\\').split('&')[1:]]
    assert len(entries)==20
    return entries

R = 1/F('.94')
r = 1/F('.99')
for cap,target in [('.888','.495'),('.872','.486')]:
    k = 2*(5-F('.9'))*F(cap)*R*(R-1)
    print('reset',cap,k,float(k))
    assert k < F(target)
a=F('.008')**2
u=F('.97')*F('.03')
v=[a+u*F(j)**2 for j in ('.04','.11','.28')]
mass=F(600000*2+1,600600*2+1)
assert all(i>F(j)**2 for i,j in zip(v,('.010','.020','.048')))
assert mass>F('.999') and mass*22/24>F('.91') and mass*6/24>F('.24')
assert mass*(2*v[0]+16*v[1]+6*v[2])/24>F('.029')**2

def cells(a,b):
    return [(a+(b-a)*i/20,a+(b-a)*(i+1)/20) for i in range(20)]
m=F('.37')
lo=F(1)
for (q,Q),(b,B),(d,D) in product(cells(F(1,3),F(2,3)),cells(F('.94'),F('.99')),cells(F('.04'),F('.12'))):
    eta = b*(q+m*(1-D))/(q+m)
    Shi=Q/(1/B-1+d)
    frac=D/(1/B-1+D)
    # residual after cancellation
    y=b-B*m*Q/(m+Q)*frac-F('.9')*(1-eta)-(Shi+F('.9'))*(1-eta)**2/(2*eta)
    lo=min(y,lo)
assert lo>F('.674')
print('lowest price bound',float(lo))

# Odd powers of (x-1)/(x+1) with rational truncation followed by integer rounding.
# At |v|<.23 the tail after degree 23 is below 1e-15.
assert 2*F('.23')**25/(25*(1-F('.23')**2))<F('1e-15')
D=10**15
def log(x):
    v=(x-1)/(x+1)
    assert abs(v)<F('.23')
    y=F(0)
    for j in reversed(range(1,24,2)):
        y=F(1,j)+y*v*v
    return F((2*D*v*y)//1,D)

for mode,mn,rms,su,cl,ch in [('A','.06006','.06019','.19','.801','.809'), ('B','.05527','.05560','.191','.821','.828')]:
    h=[F(t,1000) for t in row('h',mode)]
    q=[F(t,1000) for t in row('q',mode)]
    prob=[(1/p)/sum(1/t for t in q) for p in q]
    anchor=sum(a*b for a,b in zip(h,prob))
    z=[[a-anchor+s*F(1,4000) for s in (-1,1)] for a in h]
    assert max(abs(v) for vals in z for v in vals) < F('.872')
    assert sum(w*sum(t*t for t in x)/2 for w,x in zip(prob,z))<F('.55')**2
    # Build all joint draws from the signed site, permitting direct conditional variance calculations.
    edges={}
    for k in range(20):
        for i in z[k]:
            edges[i]=[(v,t/2) for a,t in [(k,1-q[k]),((k+1)%20,q[k])] for v in z[a]]
    pi={v:p/2 for pair,p in zip(z,prob) for v in pair}
    assert len(pi)==40 and sum(pi.values())==1
    assert all(sum(pi[i]*w for i in pi for t,w in edges[i] if t==j)==pi[j] for j in pi)
    assert max(t-i for i in pi for t,w in edges[i])<=F('.1345')
    var={i:sum(w*t*t for t,w in edges[i])-sum(w*t for t,w in edges[i])**2 for i in pi}
    assert min(var.values())>F(mn)**2
    avg=sum(pi[i]*var[i] for i in pi)
    assert avg>F(rms)**2
    assert mass*avg>F('.060' if mode=='A' else '.055')**2
    print(mode,'SD min and RMS',float(min(var.values()))**.5,float(avg)**.5)
    # 32 cells as in the main test. Use incoming and outgoing conditional means
    # for the lag product and higher precision for all logs.
    error=((R-r)/32)**2+F('5e-12')
    worst=[1]*4
    for k in range(33):
        T=r+(R-r)*k/32
        out={i:0 for i in pi}
        incoming={i:0 for i in pi}
        y2=y0=0
        for i in pi:
            for j,p in edges[i]:
                y=1+j-T*i
                assert F('.639')<y<F('1.20')
                y0+=p*pi[i]*(y-1)**2
                l=log(y)
                out[i]+=p*l
                incoming[j]+=p*l*pi[i]/pi[j]
                y2+=pi[i]*p*l*l
        assert y0<F('.172')**2
        mean=sum(pi[i]*out[i] for i in pi)
        V=y2-mean*mean
        C=sum(pi[i]*(incoming[i]-mean)*(out[i]-mean) for i in pi)
        res=[V-error-F('.18')**2,F(su)**2-V-error,C-error-F(cl)*(V+error),F(ch)*(V-error)-C-error]
        assert min(res)>0
        worst=[min(a,b) for a,b in zip(worst,res)]
    print(mode,'minimum residuals after errors',*[float(w) for w in worst])
print('PASS')
