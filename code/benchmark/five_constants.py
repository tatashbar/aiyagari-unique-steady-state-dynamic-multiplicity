"""Cross-check the curvature-five stock, spread, slack and price thresholds."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("enable assertions")
b,d,p,R0,R1=map(F,('.96','.92','.0317','1.03360','1.03364'))
m=1/b-d
assert F('.898')**16<((R0-d)/m)**25
assert (F('1.04')/F('1.16'))**16<((R0-d)/m)**25
assert F('.962')**16<((R0-d)/m)**9<((R1-d)/m)**9<F('.9624')**16
r=F('1.0306')
assert (r-d)**25*F('1.16')**16<m**25
assert (1-p)**5*r**4>b
assert p*r>F('.0325')
assert b*r>F('.9978')**5
assert F('.962')*F('.8')>F('.769') and F('.962')*F('.966')>F('.929')
q=F('.055')
def bounds(N):
    a=N.numerator
    d=N.denominator
    lo=0
    hi=10**14
    while hi>lo+1:
        t=(lo+hi)//2
        if t**5*d<=a*10**70:
            lo=t
        else:
            hi=t
    assert lo**5*d<=a*10**70<hi**5*d
    return F(lo,10**14),F(hi,10**14)
def mean(prob):
    return bounds(1/(prob/F('.8')**5+(1-prob)/F('.855')**5))
assert mean(F('.1'))[0]-mean(F('.9'))[1]>q*F('.795')
assert (1-p)*F('.795')*q+p*F('.4')>q
assert F('.962')*q>F('.0529')
for a,c in [(81,1144),(82,1132),(84,1105),(86,1080),(91,1058),
            (100,1052),(110,1048),(135,1039),(200,1026),(440,1012)]:
    u=F(a,100)
    assert max(F('.929')/u,1+F('.0529')/u)>=F(c,1000)
assert F('.929')**25>(F('1.144')*F('.8'))**25*F('1.04')**9
for pr in (F('.1'),F('.9')):
    J=F('1.285')
    assert (1-pr+pr*J**6)**5<F('1.04')**5*(1-pr+pr*J**5)**6
assert ((F('1.7')*F('.769'))**5*b/F('1.2')**5)**5>F('1.04')**9
k=F('.0135')
M=max((1-F(j,100))*sum(F(5-i,5)*(F('1.7')*F(j+1,100))**i
                      for i in range(5)) for j in range(100))
assert M<F('1.267') and M*k*F('1.04')<p*F('.65')
e=F('.08')
assert (1+F('.102')*e/(R1-d))**25*F('.898')**16>1
tau=F('.845')
assert F('.8')**-5*(1+F('.0097')*F('.006'))**13-tau<F('2.22')
assert (F('.8')+R1*F('.006'))**-5>tau
assert F('.988')*F('.102')*e*F('2.22')<F('.018')<F('.09')*F('.35')
print('PASS all scalar checks. Loss polynomial upper bound',M)
