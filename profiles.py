"""Two-sided enclosure by mode integration. Independent of verify.py imports."""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Run with assertions enabled")

def angles(k):
    l=sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(16))
    return l,l+Q(1,33*k**33)
l,u=angles(5)
L,U=angles(239)
wmin,wmax=(16*l-4*U)**2/24,(16*u-4*L)**2/24

def first(n):
    # root in radius, so use the actual difference of the two prices
    l,u=Q(n-1),Q(n)
    for _ in range(50):
        r=(l+u)/2
        val=n-1-Q((n-1)*n*(2*n-1),6*r*r)
        end=n-1-Q((n-1)*n*(2*n-1),6*n*n)
        if val>(3*r-n)/(r+n)*end:
            u=r
        else:
            l=r
    return l,u

def log_ratio(n,x):
    # log((x+n)/(2x)) = 2 atanh((n-x)/(n+3x))
    z=(n-x)/(n+3*x)
    assert 0<=z<=Q(1,5)
    low=2*sum(z**j/j for j in range(1,24,2))
    return low,low+2*z**25/(25*(1-z*z))

def delayed(a,n,x):
    val=sum(1-(j/(a*n))**2 for j in range(1,int(a*n)+1))
    lo,hi=log_ratio(n,x)
    p=4*(n/x-1)-((n/x)**2-1)/2
    return val*(p-4*hi)/n**2,val*(p-4*lo)/n**2

def direct(a,n,x):
    v=Q()
    for j in range(1,int(a*n)+1):
        y=max(x,j/a)
        v+=(1/y**2-Q(1,n*n))/2-(j/a)**2*(1/y**4-Q(1,n**4))/4
    return v

def ratios(a):
    lo,hi=Q(),Q()
    for n in range(2,11):
        x,X=first(n)
        lo+=delayed(a,n,X)[0]-direct(a,n,x)
        hi+=delayed(a,n,x)[1]-direct(a,n,X)
    lo=lo/a**2-Q(1,9*(10*a)**3)
    hi=hi/a**2+Q(25,144*(10*a)**3)
    if a==1:
        hi=hi-Q(25,144*(10*a)**3)
    assert lo<=hi
    return 1+min(lo/wmin,lo/wmax),1+max(hi/wmin,hi/wmax)

for a in [Q(1),Q(1,2),Q(3,5)]:
    lo,hi=ratios(a)
    print('a =', a, 'outward bounds x 10^7:', lo*10**7//1,-(-hi*10**7//1))

# Independent evaluation of the squared-frequency secants and a strict downturn.
def truncated(a,hi):
    y=Q()
    for n in range(2,11):
        x,X=first(n)
        if hi: y+=delayed(a,n,x)[1]-direct(a,n,X)
        else:  y+=delayed(a,n,X)[0]-direct(a,n,x)
    return a**2*y
r=Q(1,2)
for a in [Q(5,9),Q(4,7),Q(3,5)]:
    sec=(truncated(a,False)-truncated(r,True))/(a*a-r*r)
    assert sec>Q(2,25)
    print('squared-frequency secant x 10^6',sec*10**6//1)
b=Q(299,500)
delta=(truncated(b,False)-truncated(a,True)-(a*a-b*b)/200+
       (1-(b/a)**4)*(truncated(a,False)-a/9000))/b**4
assert delta>Q(24,10**6)
print('interior advantage x 10^7',delta*10**7//1)
