"""Quadratic in squared frequency. The difference within a cell is concave
after restricting to an interval with no new delayed modes.
Rational control of quadrature through an alternating geometric expansion.
"""
from fractions import Fraction as Q
from math import isqrt
if not __debug__: raise RuntimeError("Use assertions")
one=Q(1)
def gain(n,x,order):
    # q=n/r=1+t. (2+t-t^2)/(2+t)=1-t^2/(2+t)
    z=n/x-1
    return (z-sum((-1)**i*z**(i+3)/(2**(i+1)*(i+3)) for i in range(order+1)))/n**2
def br(n):
    # Solve (6n+3)*y^2-(8n^2+8n)*y+6n^2=0 with directed integer square root.
    A,B,C=6*n+3,8*n*(n+1),6*n*n
    m=10**14
    t=isqrt((B*B-4*A*C)*m*m)
    x=Q(n)-Q(B*m-t,2*A*m)
    X=x+Q(1,2*A*m)
    assert n-1<x<X<n
    return x,X,gain(n,X,22),gain(n,x,23)
def poly(p,n,x,X,D):
    # subtract direct modes integrated in reciprocal radius.
    return sum(D*u-(u*u-max(0,p-j*j/(x*x))**2)/(4*j*j) for j in range(1,n+1)
               for u in [max(Q(),p-Q(j*j,n*n))])
data={n:br(n) for n in range(2,11)}
def gap(p,last=10):
    return sum(poly(p,n,x,X,D) for n,(x,X,D,_) in data.items() if n<=last)
def band(last):
    knots=sorted({Q(1,4),Q(9,25)}|{Q(j*j,n*n) for n in range(2,last+1) for j in range(1,n+1) if 5*j<=3*n and 2*j>=n})
    # -sqrt(p)/(9*last^3) >= -(p+1/4)/(9*last^3)
    values=[(gap(p,last)-(p+Q(1,4))/(9*last**3))/p**2 for p in knots]
    return list(zip(knots,[int(z*10**7//1) for z in values]))
print('band lower bounds at knots x 10^7',band(10))
assert min(x for p,x in band(10))>70000
# Machin-free rational bounds for pi from pi/4=atan(1/2)+atan(1/3)
def low(z):
    return sum(Q((-1)**i,(2*i+1)*z**(2*i+1)) for i in range(22))
A=4*(low(2)+low(3))
B=A+4*(Q(1,45*2**45)+Q(1,45*3**45))
for a in (one,Q(1,2),Q(3,5)):
    p=a*a
    y=gap(p)/p**2-1/(9*(10*a)**3)
    Y=sum(poly(p,n,X,x,D) for n,(x,X,_,D) in data.items())/p**2+(25/(144*(10*a)**3) if a<1 else Q())
    lower=1+24*y/(B if y>=0 else A)**2
    upper=1+24*Y/(A if Y>=0 else B)**2
    print('profile',a,lower*10**7//1,-(-upper*10**7//1))


def uppergap(p):
    return sum(poly(p,n,X,x,D) for n,(x,X,_,D) in data.items())
p0=Q(1,4)
g0=uppergap(p0)
assert g0/p0**2+Q(25,144*125)<Q('.012')
assert (gap(p0)/p0**2-Q(1,9*125))*24/B**2>Q('.02217')
assert Q('.08')-Q(1,200)-Q('.012')*Q('.61')>Q('.36')**2/2
for p,_ in band(10)[1:]:
    m=(gap(p)-g0)/(p-p0)
    assert m>Q('.08')
    print('secant',p,m*10**6//1)
p=Q(9,25)
q=Q(299,500)**2
turn=gap(q)/q**2-uppergap(p)/p**2-(p-q)/(200*q**2)-Q(1,15000)*(1/q**2-1/p**2)
assert turn>Q('.000024')
print('turn lower x 10^7',turn*10**7//1)

# Independent comparison of the vanishing-excursion threshold with the trials.
# b=n+1, z=b/r-1, c=(2n+1)/(6b), e=1/(2b).
# The saving integrand becomes n/b^2 (e*z-3*c*z^2-c*z^3)_+.
N=512
loss=Q(1,144*N**3)
for n in range(1,N+1):
    b=n+1
    c,e=Q(2*n+1,6*b),Q(1,2*b)
    M=10**14
    t=isqrt((9*(2*n+1)+12)*M**2//(2*n+1))
    x=Q(t-3*M,2*M)
    X=x+Q(1,2*M)
    assert 0<x<X<one/n and c*x*(3+x)<=e<=c*X*(3+X)
    loss+=Q(n,b*b)*(e*X**2/2-c*x**3-c*x**4/4)
sav=Q()
for n,u in enumerate([38,34,32,31,30,29,29,28,28,28,28]+[27]*9,1):
    b=n+1
    w=n+Q(u,100)
    s=b/w
    C=n*b*(2*n+1)//6
    sav+=Q(n,2*b*b)*(s*s-1)-Q(C,4*b**4)*(s**4-1)-(n-Q(C,b*b))*gain(b,w,23)
mon=1-24*loss/A**2
trial=1-24*sav/B**2
assert mon>Q('.996671') and trial<Q('.991972')
assert 1-Q('.991972')/Q('.996671')>Q('.0047')
print('monotone lower, trial upper x 10^8',mon*10**8//1,-(-trial*10**8//1))
