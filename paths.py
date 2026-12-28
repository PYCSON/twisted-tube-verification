# Python 3.10+, exact arithmetic. Checks finite open paths, including caps.
from fractions import Fraction as Q
from itertools import pairwise
from random import Random
if not __debug__: raise RuntimeError("Enable assertions")
def geom(P):
    ts=[Q(0)]
    for x,y in pairwise(P):ts.append(ts[-1]+abs(y-x))
    def hits(v):
        for i,(x,y) in enumerate(pairwise(P)):
            if min(x,y)<v<max(x,y):
                yield ts[i]+abs(v-x),1 if y>x else -1,i
    return ts,hits
def roots(P,r):
    T,hits=geom(P)
    C=[]
    for l,h in pairwise(sorted(set(P+[x-r for x in P]))):
        v=(l+h)/2
        for (a,s,i),(b,u,j) in pairwise(hits(v)):
            if s<0:continue
            top=max(P[i+1:j+1])
            if top<v+r:
                assert u<0
                C.append((a-(v-l),b+(v-l),l,top-l))
    return [(a,b,v,h) for a,b,v,h in C
            if not any(x<=a and b<=y and (x<a or b<y) for x,y,_,_ in C)]
def audit(P,r):
    T,hits=geom(P)
    R=roots(P,r)
    assert sum(b-a for a,b,v,h in R)<=T[-1]
    assert all(b<=x or y<=a for i,(a,b,v,h) in enumerate(R) for x,y,_,_ in R[:i])
    N=[0]*5
    seen=set()
    for rev in range(2):
        if rev:
            P=P[::-1]
            T,hits=geom(P)
            R=[(T[-1]-b,T[-1]-a,v,h) for a,b,v,h in R]
            assert set(R)==set(roots(P,r))
        walls=sorted(set(P+[x-r for x in P]+[z for a,b,v,h in R for z in (v,v-r)]))
        def down(a,b):
            return sum(max(Q(),min(b,v)-max(a,u)) for ((u,v),(x,y)) in
                       zip(pairwise(T),pairwise(P)) if x>y)
        for l,h in pairwise(walls):
            for wall in ((2*l+h)/3,(l+2*h)/3):
                A=sorted([(w,0,k) for w,k,i in hits(wall)]+[(w,1,k) for w,k,i in hits(wall+r)])
                for (x,e,k),(z,f,j) in pairwise(A):
                    if (e,k,f,j)!=(0,1,1,1):continue
                    tot=Q()
                    N[0]+=1
                    for a,b,v,m in R:
                        d=2*down(max(x,a),min(z,b))
                        if not d:continue
                        N[1]+=1
                        assert x<a<z and wall<v<wall+r
                        if m<r:assert (a,b,1-rev) not in seen
                        seen.add((T[-1]-b,T[-1]-a,rev))
                        if m==r:N[2]+=1
                        if wall+r>v+m:
                            assert d==b-a
                            N[3]+=1
                        else:
                            w=next(t for t,k,i in hits(wall+r) if a<t<b)
                            # First hit duration minus net rise is twice backward time.
                            assert d==w-a-(wall+r-v)
                            N[4]+=1
                        tot+=d
                    assert tot==z-x-r
    return N
rng=Random(581422)
tot=[0]*5
for i in range(120):
    P=[Q(x,101) for x in rng.sample(range(1,101),18)]
    if i%4==0:P[4]=P[3]+Q(1,10**9)
    r=Q(1+i%5,7)
    for path in (P,[-x for x in P]):
        tot=[x+y for x,y in zip(tot,audit(path,r))]
print('crossings, charged groups, full, whole, early',tot)
assert min(tot)>0
