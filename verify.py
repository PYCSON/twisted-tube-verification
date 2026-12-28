if not __debug__: raise RuntimeError('Enable assertions')
# Python 3.10+, standard library, exact rational inequalities.
from fractions import Fraction as Q
rows="""1 1.25 0.067 0.14 0.31 0.7 0.22
1.25 1.3 0.109 0.164 0.31 0.76 0.115
1.3 1.34 0.134 0.179 0.31 0.82 0.08
1.34 1.36 0.144 0.186 0.31 0.86 0.06
1.36 1.375 0.1497 0.1895 0.31 0.88 0.048
1.375 1.39 0.1515 0.1908 0.312 0.88 0.044
1.39 1.42 0.1486 0.1901 0.324 0.88 0.048
1.42 1.46 0.1391 0.188 0.342 0.83 0.075
1.46 1.5 0.1244 0.184 0.358 0.8 0.09
2 3 0.128 0.195 0.382 0.76 0.079
3 10 0.112 0.195 0.382 0.7 0.1
1.5 1.65 0.108 0.18 0.424 0.75 0.13
2 10 0.069 0.18 0.56 0.72 0.2
1.65 2 0.043 0.16 0.59 0.75 0.28""".splitlines()
h=Q(1,2)
gap=Q(1,10**6)
pad=Q(1,10**9)
cnt=0
def check(a,b):
    # y in [a,b], r=n-y; only upper bounds are needed
    global cnt
    cnt+=1
    x,X=n-b,n-a
    t=1+max((b-h)/(3*x),(b-h)/(3*X))
    f=2*b*(1-a)*t-Q(1,3)
    z=b/(2*n)+Q(2,3)*max((b-h)*(1-a),(b-h)*(1-b))
    g=max(0,z)*2*X/(2*X+a)
    p=f/2+X/(6*n)
    w=X/(2*X+a)*(1+Q(1,3*n)-2*a/3)
    if min(f,g)<=D-gap and min(p,b*w)<=M-gap and (w<=k-gap or p<=(k-gap)*a):
        return
    assert b-a>Q(1,10**12),(i,n,a,b,f,g,p,w)
    check(a,(a+b)/2)
    check((a+b)/2,b)
for i,row in enumerate(rows,1):
    l,u,D,M,k,th,eps=map(Q,row.split())
    assert min(M-D,k-M)>Q('.004')
    assert min(Q(1,6)-5/(248*l)-D,Q(1,4)-M/(2*l)-k/4,Q(276,1000)-D/2-M)>Q(3,10000)
    for n in range(2,11):
        a,b=max(0,n-u),min(1,n-l)
        if i==13:b=min(b,Q(3,7))
        if i in (10,11):a=max(a,Q(3,7))
        if a<b:check(Q(a),Q(b))
print('rows',cnt)
from functools import lru_cache
from itertools import pairwise
from collections import Counter
a0=Q(0)
one=Q(1)
six=Q(1,6)
def cut(a,A):
    return (a+A)/2 if A!=inf else 2*a
inf=float('inf')
def J(x):
    t=x-int(x)
    return six-t*(t-1)*(t-h)/(3*x)
@lru_cache(100000)
def jr(x,X):
    e=1/(62*x)
    lo=max(Q('.153'),six-e)
    hi=min(Q(3,16),six+e)
    assert type(x)==Q and (X==inf or type(X)==Q)
    if X!=inf:
        m=(x+X)/2
        j=J(m)
        err=(X-x)/(12*x)
        lo=max(lo,j-err)
        hi=min(hi,j+err)
        if int(x)==int(X) or int(x)+1==X:
            u=x-int(x)
            v=X-int(x)
            p=min(u*(1-u),v*(1-v))
            P=h*h if u<=h<=v else max(u*(1-u),v*(1-v))
            lo=max(lo,six+(u-h)*(P/(3*x) if u<h else p/(3*X)))
            hi=min(hi,six+(v-h)*(P/(3*x) if v>=h else p/(3*X)))
    assert type(lo)==Q and type(hi)==Q and lo<=hi
    return lo,hi
def jp(x):
    return six if x<1 else Q('.0851')/x
def side(a,A,b,B,z,Z,depth=0):
    count['all']+=1
    if A+B<1 or B+Z<2*l*th:return
    p=1-z/(2*u)
    if B!=inf:p=min(p,B/(2*l),B/(B+z))
    sm=A<=h
    if sm:
        V=h-A/3-D/(2*l)
        w=min(k,Q('.33'),M/A)
        U=k
    else:
        V=jr(a,A)[0]-D*(min(1,A/(2*l)) if A!=inf else 1)
        w=min(k*a,Q('.15'),M)
        U=M if A==inf else min(M,k*A)
    alpha=eps*V
    slope=(1-eps)*w
    R=max(alpha+slope*(1-p),V-(1-eps)*p*U)
    R-=pad
    assert type(R)==Q and R>=0
    x=max(Q(1),a+b)
    y=max(2*l*th,b+z)
    der=jp(b)+six/x
    if not sm and max(a0,der-slope/(2*u))*Z<=alpha-pad:return
    upper=min(jp(b)+six/y,2*Z/3,Z/b)
    if sm and upper<=R:return
    R0=R*a if sm else R
    if der*Z<=R0 or (not sm and A!=inf and upper*A<=R0):return
    S=jr(x,A+B)[1]-jr(b,B)[0]+jr(y,B+Z)[1]-jr(x+z,A+B+Z)[0]
    if S<=R0:return
    assert depth<70,(i,a,A,b,B,z,Z,R0,S)
    lens=[(A-a)/(1+a) if A!=inf else 1/a,(B-b)/(1+b) if B!=inf else 1/b,(Z-z)/(1+z)]
    k0=lens.index(max(lens))
    box=[a,A,b,B,z,Z]
    m=cut(*box[2*k0:2*k0+2])
    for j0 in (0,1):
        nb=box.copy()
        nb[2*k0+j0]=m
        side(*nb,depth+1)
for i,row in enumerate(rows,1):
    l,u,D,M,k,th,eps=map(Q,row.split())
    count=Counter()
    for a,A in pairwise([a0,h,Q(2),Q(8),inf]):
        for b,B in pairwise([h,one,Q(4),Q(8),inf]):
            side(a,A,b,B,a0,2*u)
    print('row',i,count['all'],flush=True)
def halfcheck(kind,x,X,dep=0):
    count[kind]+=1
    assert dep<60,(kind,i,x,X)
    if kind=='t':
        if jr(2*l*x,2*u*X)[0]-pad>=M+x*(D-M+eps*M):return
    else:
        j=jr(x,X)[0]-pad
        if j>=M-(M-D)*x/(2*u):return
        if jp(x)+pad+max(0,M-j)/x<=Q('.30')*max(0,1-X/(2*l),(j-D)/(M-D)):return
    m=(x+X)/2
    halfcheck(kind,x,m,dep+1)
    halfcheck(kind,m,X,dep+1)
def mid(s,S,p,P,dep=0):
    count['m']+=1
    if p>S:return
    j=max(Q('.153'),six-1/(62*max(one,2*l*s)))-pad
    Y=a0 if j>=M-(M-D)*s else M-j
    d1,d2=Q('.095'),Q('.027')
    if p>0:
        b=2*l*p
        d1=min(d1,Q('.0851')/b)
        d2=min(d2,1/(62*b)+1/(62*(b+h)))
    d1+=pad
    d2+=pad
    t=1-min(P,S)
    if t*min(2*M,Q('.30'))>=d1+Y/(2*l*s) and t*(min(M,Q('.15'))-Y)>=d2:return
    assert dep<80,(i,s,S,p,P)
    if S-s>=P-p:
        m=(S+s)/2
        mid(s,m,p,P,dep+1)
        mid(m,S,p,P,dep+1)
    else:
        m=(P+p)/2
        mid(s,S,p,m,dep+1)
        mid(s,S,m,P,dep+1)
for i,row in enumerate(rows,1):
    l,u,D,M,k,th,eps=map(Q,row.split())
    count=Counter()
    assert D-M+eps*M<0 and jr(2*l,2*u)[0]-pad>=D+2*eps*M
    halfcheck('t',th,one)
    halfcheck('s',one,2*u)
    mid(Q(1,4),th,a0,th)
    print(i,count)
def target(a,b,d,e,dep=0):
    global total
    total+=1
    r,R=n-b,n-a
    if d>2*R:return
    assert dep<80,(n,a,b,d,e)
    P=h*h if a<=h<=b else max(a*(1-a),b*(1-b))
    s=2*P*(1+max((b-h)/(3*r),(b-h)/(3*R)))-Q(1,3)
    z=b/(2*n)+Q(2,3)*max((b-h)*(1-a),(b-h)*(1-b))
    bound=max(0,min(s,2*R/(2*R+a)*max(0,z)))
    x,X=r+d,R+e
    v=a0
    if int(x)==int(X):
        u=x-int(x)
        U=X-int(x)
        v=max(a0,2*r-e)*min(u*(1-u),U*(1-U))*(1-six/x)/X
    gap=d/(2*(R+d))+2*jr(d,e)[0]-Q(1,3)+v-(1+e/(2*r))*bound
    if gap>Q(1,10**6):return
    if b-a>e-d:
        m=(a+b)/2
        target(a,m,d,e,dep+1)
        target(m,b,d,e,dep+1)
    else:
        m=(d+e)/2
        target(a,b,d,m,dep+1)
        target(a,b,m,e,dep+1)
total=0
for n in range(2,11):target(a0,one,one,Q(2*n))
print('target',total)
# Exact band calculation, q=n/r. Upper log by alternating series.
def F(t):
    k=int(t)
    return k-Q(k*(k+1)*(2*k+1),6)/t**2
def poly(n,y):
    return (6-8*y)*n*n+(6*y*y-8*y)*n+3*y*y
def cell(n):
    l,r=Q(0),Q(1)
    for j in range(35):
        m=(l+r)/2
        if poly(n,m)>0:l=m
        else:r=m
    t=n/(n-l)
    x=(t-1)/2
    logup=sum((-1)**(j+1)*x**j/j for j in range(1,22))
    return n-r,(4*(t-1)-(t*t-1)/2-4*logup)/(n*n)
def straight(a,n,r):
    s=Q(0)
    for j in range(1,int(a*n)+1):
        x=max(r,j/a)
        s+=(1/x**2-Q(1,n*n))/2-(j/a)**2*(1/x**4-Q(1,n**4))/4
    return s
table={n:cell(n) for n in range(2,11)}
def LB(a):
    return sum(w*F(a*n)-straight(a,n,r) for n,(r,w) in table.items())/a**2-1/(9*(10*a)**3)
low=Q(1)
for i in range(500,600):
    a=Q(i,1000)
    b=Q(i+1,1000)
    low=min(low,(a/b)**2*(LB(a)+h)-h)
print("band floor in millionths",low*10**6//1)
assert low>Q('.007')

# Scalar barriers, outside the finite boxes
tau=Q(1,10**14)
assert 5*tau<pad and 2*tau*1000+40*tau<gap
assert Q(1,2)+Q(1,18)+2*tau<Q('.56')-Q('.004')
assert Q(1,2)+Q(1,12)+2*tau<Q('.59')-Q('.004')
assert Q(1,12)+Q(1,576)<Q('.0851')
assert Q(15,98)>Q('.153')+pad
assert 45**2<16*Q('127.4') and six-Q(1,62)/Q('1.25')>Q('.153')
assert 2*Q('.153')-six-Q(1,62)-3*tau>Q('.123')
assert min(h-Q('.4')/3-Q('.095'),Q(1,3)-5/Q(62))-2*tau>Q('.25')
l,D,M,k,th,eps=map(Q,'10 .078 .20 .52 .46 .20'.split())
p=Q(3,4)+Q(3,88)
assert p/22+Q(2,3)*(p-h)*(1-p)<Q('.077')
assert Q(3,16)*(1+Q(1,33))**2<Q('.1991')
assert M/(2*l)+k*th<Q('.25')
assert Q('.276')-tau-2*D*th>M
assert Q('.153')-tau>(M+D)/2
assert 2*(Q('.0851')+M-Q('.153')+2*tau)<Q('.30')
Z=2*l*th
assert six-1/(62*Z)-tau>max(M+th*(D-M+eps*M),D+2*eps*M)
for small in (False,True):
    V=(Q(1,3)-D/(2*l) if small else Q('.153')-D)-tau
    U=k if small else M
    H=Q('.095')+six/Z if small else Q('.027')+2/(62*Z)
    assert H+4*tau < V-(1-eps)*Q('.2')*U
    H=Q('.0851')/4+six/Z if small else Q(2,62*4)+2/(62*Z)
    assert H+4*tau < eps*V
assert Q(2,15)-D-Q(2,62*5)>Q('.04')
assert (1-Q(1,60))/2-Q('.40')-6*tau>Q('.09')
assert (1-Q('.658')/2)/(1-Q('.658')/6)*(1-1/(9*Q('.6')**2))-1+1/(Q('.6')*(3-Q('.656')))**2>Q('.026')
print("scalar checks passed")
