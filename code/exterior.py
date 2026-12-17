"""Rational checks for the exterior estimates in the sharp upper bound."""
from fractions import Fraction as F
from math import factorial, isqrt

def check(value):
    if not value:
        raise ArithmeticError("Failed exterior comparison")

def fraction_ceil_root(x):
    scale = 10**22
    lo = isqrt(x.numerator*scale**2//x.denominator)
    return F(lo, scale), F(lo+1, scale)

def atan_bounds(x):
    lower = sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(16))
    return lower, lower+x**33/33

def exponential_poly(x, degree):
    return sum(x**k/factorial(k) for k in range(degree+1))

def exp_low(x):
    check(abs(x)<1)
    return exponential_poly(x, 13)

def exp_high(x):
    check(abs(x)<1)
    if x <= 0:
        return exponential_poly(x, 14)
    return exponential_poly(x, 14)+2*x**15/factorial(15)

# Machin's identity gives a rational enclosure for pi.
a,b = atan_bounds(F(1,5))
c,d = atan_bounds(F(1,239))
pi_lower, pi_upper = 16*a-4*d, 16*b-4*c
zero, one = F(0), F(1)
bl = fraction_ceil_root(2/pi_upper)[0]
bu = fraction_ceil_root(2/pi_lower)[1]
def CDF_upper(x):
    check(0<x<1)
    terms=sum((-1)**k*x**(2*k+1)/(2**k*factorial(k)*(2*k+1)) for k in range(11))
    return (1+bu*terms)/2

def j_exp_half(z,u=None):
    xl,xu = (u,u) if u is not None else (bl*exp_low(-z),bu*exp_high(-z))
    return CDF_upper(xu)+exp_high(z-xl*xl/2)/2

for z,p in [(F('-.1'),F('.26')),(F('.1'),F('.36'))]:
    check(j_exp_half(z)<exp_low(F('.27701')/2+z*p))
    print(f'support exterior at {float(p)} < 0.27701')

for u in [F('.63'),F('.98')]:
    check(j_exp_half(zero,u)*j_exp_half(zero)<exp_low(F('.27692')))
    print(f'threshold exterior at {float(u)} < 0.27692')

for p in [F('.26'),F('.36')]:
    z=F('.09')
    exponent=F('.27627')+2*z*p+F('.246')*fraction_ceil_root(p)[0]-(bu/2+F('.035')/4)*p
    check(j_exp_half(z)<exp_low(exponent/2))
    print(f'mean strategy exterior at {float(p)} < 0.27627')

m,t=F('.847'),F('.492')
check(1/m**2>F('1.390528'))
check(m*t+fraction_ceil_root((1-m**2)*(1-t**2))[1]<F('.88'))
check(F('.71')**2>F('.5'))
print('projection bound < 0.88')

# Direction tilt. Bound the expectation of exp((|G| - b(G^2+1)/2)/2).
al=1+bl/2
root_lo=fraction_ceil_root(al)[0]
check(2*CDF_upper(1/(2*root_lo))*exp_high(-bl/4+1/(8*al))<root_lo*exp_low(F('.035')/4))
print('direction tilt log moment < 0.00875')
