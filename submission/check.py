"""Ball enclosures for the bounds (SI)."""
from flint import arb,ctx
ctx.prec=140
pi=arb.pi()
hbar=arb('6.62607015e-34')/(2*pi)
kb=arb('1.380649e-23')
c=arb(299792458)
R=arb('1e-6')
h=arb('1e-7')
V=pi*R**2*h
rho=arb(19300)
Z=arb('1.37e16')**2/arb('5.32e13')

def check(x):
    if not x: raise ArithmeticError
def bound(N,T,s,target):
    s=arb(s)
    b=hbar/(kb*T)
    y=4*R*(s/2).sinh()/(c*b)
    check(N>2 and N*s>=1 and y<1)
    z=arb(3)
    F=2/y**2*(z.zeta(1-y)+z.zeta(1+y)-2*z.zeta())-24*arb(5).zeta()
    K=hbar*Z**2*N*(-s*N).exp()*(1+2*s.cosh())**2
    K/=8*pi**3*rho*c**6*R**2*(1-(-s*(N-2)).exp())**2
    v=K*V*F/b**5
    check(v>0 and v<arb(target))
    return v
cases=[(8,100,'4.49','0.00034'),(14,300,'2.59','0.0095'),
       (16,300,'2.61','0.000060'),(20,300,'2.65','2.0e-9'),
       (30,600,'1.60','4.0e-6'),(60,1000,'1.04','6.7e-11')]
for row in cases:
    print(*row[:3],bound(*row).str(10))
for bad in [(2,300,'2.59','0.0095'),(14,300,'3','0.0095'),
            (14,300,'0.01','1.e40'),(14,300,'2.59','0.009')]:
    try: bound(*bad)
    except ArithmeticError: continue
    raise ArithmeticError("changed record accepted")
print("four altered numerical claims rejected")
