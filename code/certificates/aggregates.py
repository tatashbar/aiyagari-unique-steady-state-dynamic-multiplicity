"""Section 7. Bound the limiting output and consumption ratios using the
certified cycle box and the aggregate resource constraint, in units of K_*.
Importing cycle first verifies existence in that box. No floating point.
"""
from cycle import center, radius, prices, J, I, q, F, S, a, d, Rstar
from unique import Z

def in_open_interval(value, lower, upper):
    assert F(lower) < F(value.l, S) <= F(value.u, S) < F(upper)
    print(lower, '< ratio <', upper)

capital = [I(q(z-radius).l, q(z+radius).u) for z in center]
output = [q((Rstar-d)/a)*prices(J(z,Z))[0].v for z in capital]
consumption = [output[i]+q(d)*capital[i]-capital[1-i] for i in (0,1)]
assert all(c.l>0 for c in consumption)
print('Limiting high-capital phase relative to low-capital phase')
print('Output')
in_open_interval(output[0]/output[1], '1.000939', '1.000940')
print('Consumption')
in_open_interval(consumption[0]/consumption[1], '1.05096', '1.05097')
