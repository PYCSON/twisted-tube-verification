"""Second check of finite rational inequalities. Run after saving the TeX source.
No input from verify.py. Only bernstein.py is required in this directory.
"""
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from pathlib import Path
from runpy import run_path
aux=run_path(str(Path(__file__).resolve().with_name("bernstein.py")))
bern,rows,zero,o,h,c=(aux[k] for k in ("bern","rows","zero","o","h","c"))
if not __debug__: raise SystemExit("enable assertions")
count=Counter()
guard=F(1,10**6)
pad=F(1,10**8)
# Both trial bounds for 2r delta are ratios of cubics and positive affine functions.
# Convert their values at 0,1/3,2/3,1 to Bernstein ordinates on the requested interval.
def controls(data):
    a,b,d,e=data
    return a,(18*b-9*d-5*a+2*e)/6,(18*d-9*b-5*e+2*a)/6,e
def price(n,y):
    r=n-y
    # Unnormalized affine residuals in Q, for d=0 and d=y.
    C=(n-1)*n*(2*n-1)//6
    w=2*(n-1)-4*r/3+1
    return (w*r*r-2*C,r),((2*r-y)*(n-1-F(C,n*n))*2*r-(2*r+y)*(2*r/3-h)*2*r,2*r+y)
@lru_cache(None)
def controls_on(n,a,b):
    vals=[price(n,a+(b-a)*i/3) for i in range(4)]
    return tuple((controls([v[j][0] for v in vals]),controls([v[j][1] for v in vals])) for j in range(2))
def certify(n,a,b,dep=0):
    count['trial']+=1
    assert dep<60
    pairs=controls_on(n,a,b)
    def upper(alpha,beta):
        # Require numerator <= (alpha + beta*y)*denominator.
        for j in (0,1):
            num,den=pairs[j]
            rhs=controls([(alpha+beta*y)*price(n,y)[j][1] for y in [a+(b-a)*i/3 for i in range(4)]])
            if all(d>0 and x<=y for x,y,d in zip(num,rhs,den)):return True
        return False
    if upper(D-guard,0) and upper(2*(M-guard)-F(1,3),F(1,3*n)) and upper(-F(1,3),2*(k-guard)+F(1,3*n)):return
    m=(2*a+b)/3
    certify(n,a,m,dep+1);certify(n,m,b,dep+1)
# bound the terminal height and all uncapped upward slopes by control ratios
def height(x,X,dep=0):
    count['height']+=1
    assert dep<50
    if bern(2*l*x,2*u*X)[0]-pad>=M-x*(M-D-eps*M):return
    t=(x+2*X)/3
    height(x,t,dep+1);height(t,X,dep+1)
def rising(x,X,dep=0):
    count['slope']+=1
    assert dep<50
    j=bern(x,X)[0]-pad
    if j>=M-(M-D)*x/(2*u):return
    if (F('.0851')+max(zero,M-j)+pad*X)/x<=F('.30')*max(1-X/(2*l),(j-D)/(M-D)):return
    t=(x+2*X)/3
    rising(x,t,dep+1);rising(t,X,dep+1)
# For each p it suffices to check s=max(p,1/4), since Y and Y/s decrease.
def middle(a,b,dep=0):
    count['medium']+=1
    assert dep<60
    s=max(a,F('.25'))
    j=max(F('.153'),c-o/(62*max(o,2*l*s)))-pad
    Y=M-j if j<M-s*(M-D) else zero
    p=2*l*a
    e1,e2=F('.095'),F('.027')
    if p:
        e1=min(e1,F('.0851')/p)
        e2=min(e2,(o/p+o/(p+h))/62)
    if (1-b)*min(2*M,F('.3'))>=e1+pad+Y/(2*l*s) and (1-b)*(min(M,F('.15'))-Y)>=e2+pad:return
    t=(a+2*b)/3
    middle(a,t,dep+1);middle(t,b,dep+1)
def exclusion(n,a,b,d,e,dep=0):
    count['long']+=1
    assert dep<75
    r,R=n-b,n-a
    if d>2*R:return
    e=min(e,2*R)
    upper=min(max(v/w for v,w in zip(num,den)) for num,den in controls_on(n,a,b))
    # use the concavity of d/(2(r+d)) - d*upper/(2r) at fixed r
    lower=min(x/(2*(R+x))-(1+x/(2*(r if upper>=0 else R)))*upper for x in (d,e))
    lower+=2*bern(d,e)[0]-F(1,3)
    if lower>guard:return
    x,X=r+d,R+e
    q,t=x-int(x),X-int(x)
    if t<=1:
        lower+=max(zero,2*r-e)*min(q*(1-q),t*(1-t))*(1-c/x)/X
    if lower>guard:return
    if b-a>=e-d:
        t=(a+b)/2
        exclusion(n,a,t,d,e,dep+1);exclusion(n,t,b,d,e,dep+1)
    else:
        t=(d+e)/2
        exclusion(n,a,b,d,t,dep+1);exclusion(n,a,b,t,e,dep+1)
for i,(l,u,D,M,k,theta,eps) in enumerate(rows,1):
    assert D-M+eps*M<0 and bern(2*l,2*u)[0]-pad>=D+2*eps*M
    for n in range(2,11):
        a,b=max(zero,n-u),min(o,n-l)
        if i==13:b=min(b,F(3,7))
        if i in (10,11):a=max(a,F(3,7))
        if a<b: certify(n,a,b)
    middle(zero,theta)
    rising(o,2*u)
    height(theta,o)
for n in range(2,11):
    for d in range(1,2*n):
        exclusion(n,zero,o,F(d),F(d+1))
print('Second enclosures',sorted(count.items()))
