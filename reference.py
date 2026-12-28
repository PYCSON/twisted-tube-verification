"""Rational enclosures for one-way references and twenty explicit trials."""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Run with assertions enabled")

def atan_bounds(m):
    x=Q(1,m)
    lo=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(14))
    return lo,lo+x**29/29

a,b=atan_bounds(5)
c,d=atan_bounds(239)
Wlow=(16*a-4*d)**2/24
Whigh=(16*b-4*c)**2/24
N=8192
scale=10**18
loss=Q(1,3*(N+1)**2)
for n in range(1,N+1):
    b=n+1
    C=n*b*(2*n+1)//6
    h=Q(n*b*b-C,b**3)
    # Evaluate the original cubic strictly inside the cell.
    left,right=n,b
    for j in range(44):
        m=Q(left+right,2)
        if n*m*m-C > h*m**3:
            right=m
        else:
            left=m
    def p(x):
        return -Q(n,2*x*x)+Q(C,4*x**4)+h/x
    upper=p(b)+Q(n,2*left**2)-Q(C,4*right**4)-h/right
    assert upper>=0
    loss+=Q(-(-upper*scale//1),scale)
gain=Q(0)
for n,u in enumerate([38,34,32,31,30,29,29,28,28,28,28,27,27,27,27,27,27,27,27,27],1):
    a=n+Q(u,100)
    b=n+1
    C=n*b*(2*n+1)//6
    F=n-Q(C,b*b)
    def poly(x):
        return -Q(n,2*x*x)+Q(C,4*x**4)+F*(-Q(1,2*x*x)+Q(4,b*x))
    z=(b-a)/(b+3*a)
    log_lo=2*sum(z**i/i for i in range(1,24,2))
    gain+=poly(b)-poly(a)+F*Q(4,b*b)*log_lo
lower=1-loss/Wlow
upper=1-gain/Whigh
print('reference ratio, lower rounded down x 10^8:',lower*10**8//1)
print('trial ratio, upper rounded up x 10^8:',-(-upper*10**8//1))
print('separation, lower rounded down x 10^8:',(lower-upper)*10**8//1)
assert lower>Q('.996671') and upper<Q('.991972') and lower-upper>Q('.00469')
