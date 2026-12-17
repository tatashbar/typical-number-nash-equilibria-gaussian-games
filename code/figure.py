"""Illustrate the mean-count formula. No approximate point is used as a bound."""
from pathlib import Path
from math import log, exp, pi, sqrt, erf

def cdf(x):
    return (1+erf(x/sqrt(2)))/2

def mean(p):
    a,b=0.,4.
    for _ in range(70):
        u=(a+b)/2
        if p*u*cdf(u)<(1-p)*exp(-u*u/2)/sqrt(2*pi):
            a=u
        else:
            b=u
    return 2*(-p*log(p)-(1-p)*log(1-p)-p*log(2)+(1-p)*log(cdf(u))-p*u*u/2)

def point(p,y):
    return f"({(p-.27)*140:.5f},{(y-.276)*600:.5f})"

t=sqrt(2/pi)
v=cdf(t)+exp(-1/pi)/2
b=2*log(v)
p=exp(-1/pi)/(2*v)
s=.27724911583
x=.30350612382
assert abs(mean(p)-b)<1e-14
assert .28127<mean(x)<.28128
coords=[point(.27+i*.0005,mean(.27+i*.0005)) for i in range(181)]
data=[r'\def\meanpath{'+(' --\n'.join(coords))+'}',
      r'\def\maxpoint{'+point(p,b)+'}',r'\def\typicalpoint{'+point(x,s)+'}',
      r'\def\attypical{'+point(x,mean(x))+'}']
Path('build/curve.tex').write_text('\n'.join(data)+'\n')
print('Figure 1. Mean exponent, maximizing fraction, mean at the typical fraction')
print(f'{b:.10f}   {p:.10f}   {mean(x):.10f}')
