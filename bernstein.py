"""Separate enclosure for the price certificate, using Bernstein control ratios.
Input: the 14 finite rows in the manuscript. No imports from the original verifier.
Python 3.10+. Fractions are exact. None represents an unbounded right endpoint.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from itertools import pairwise, product
from collections import Counter
import sys
if not __debug__: raise RuntimeError("Use assertions")
table_path=Path(__file__).resolve().with_name("rows.txt")
source=table_path.read_text(encoding="utf-8")
if len(sys.argv)>1:
    manuscript=Path(sys.argv[1]).read_text(encoding="utf-8")
    assert source in manuscript, "Check parameter table"
rows=[tuple(map(F,line.rstrip('\\').split('&')[1:])) for line in source.splitlines()
      if line[:1].isdigit() and line.count('&')==7 and 'infty' not in line]
assert len(rows)==14
o=F(1); h=o/2; c=o/6; zero=F(); pad=F(1,10**8)
def plus(*terms):
    return None if None in terms else sum(terms)
def infcut(x,X):
    if X is None: return 3*x
    return (x+X)/2
def wid(x,X):
    if X is None: return 1/(1+x)
    return (X-x)/((1+x)*(1+X))
def N(x,k):
    v=x-k
    return c*x-v*(v-h)*(v-1)/3
def DN(x,k):
    v=x-k
    return v*(1-v)
@lru_cache(250000)
def bern(x,X):
    assert x>=h and (X is None or X>=x)
    lo=max(F('.153'),c-1/(62*x))
    hi=min(F(3,16),c+1/(62*x))
    if X is None or X-x>3:return lo,hi
    # On a single cell J_0=N(x)/x. Bernstein controls of numerator
    # and denominator in degree three are divided pairwise.
    vals=[]
    for k in range(int(x),int(X)+1):
        a,b=max(x,F(k)),min(X,F(k+1))
        if b<a:continue
        A,B=N(a,k),N(b,k)
        vals.extend([A/a,(3*A+(b-a)*DN(a,k))/(2*a+b),
                    (3*B-(b-a)*DN(b,k))/(2*b+a),B/b])
    lo=max(lo,min(vals)); hi=min(hi,max(vals))
    assert lo<=hi
    return lo,hi
def jp(x):
    return c if x<1 else F('.0851')/x
def split(box):
    j=max(range(len(box)),key=lambda i:wid(*box[i]))
    a,b=box[j]
    q=infcut(a,b)
    assert a<q and (b is None or q<b)
    for new in [(a,q),(q,b)]: yield box[:j]+(new,)+box[j+1:]
def mixed(box,level=0):
    (a,A),(b,B),(z,Z)=box
    assert level<110,(idx,box)
    out['tested']+=1
    s,t=plus(A,B),plus(B,Z)
    if (s!=None and s<1) or (t!=None and t<2*l*theta):
        out['empty']+=1
        return
    # p <= 1-z/(2u), b/(2l), b/(b+z)
    p=1-z/(2*u)
    if B!=None:
        p=min(p,B/(2*l),B/(B+z))
    small=A is not None and A<=h
    if small:
        # Everything divided by A_actual. No division by its lower endpoint.
        v=h-A/3-D/(2*l)
        w=min(k,F('.33'),M/A)
        upper=k
    else:
        v=bern(a,A)[0]-D*(1 if A==None else min(o,A/(2*l)))
        w=min(k*a,F('.15'),M)
        upper=M if A==None else min(M,k*A)
    alpha=eps*v
    slope=(1-eps)*w
    rhs=max(alpha+slope*(1-p),v-(1-eps)*p*upper)-pad
    assert rhs>=0
    X=max(o,a+b)
    Y=max(2*l*theta,b+z)
    # bounds from integrating once and twice, using only 1/6 below x=1.
    cross=min(jp(b)+c/Y,2*Z/3,Z/b)
    if (small and cross<=rhs) or (not small and A!=None and A*cross<=rhs):
        out['da']+=1
        return
    bound=rhs*a if small else rhs
    dz=jp(b)+c/X
    if dz*Z<=bound:
        out['dz']+=1
        return
    if not small and max(0,dz-slope/(2*u))*Z<=alpha-pad:
        out['cancel']+=1
        return
    # Four primitive enclosures. Use the feasible lower endpoints.
    y=bern(X,s)[1]+bern(Y,t)[1]-bern(b,B)[0]-bern(max(X+z,Y+a),plus(s,Z))[0]
    if y<=bound:
        out['bern']+=1
        return
    for sub in split(box):mixed(sub,level+1)
if __name__=='__main__':
    grand=Counter()
    for idx,(l,u,D,M,k,theta,eps) in enumerate(rows,1):
        out=Counter()
        for a,b in product(pairwise([zero,h,o,3*o,9*o,None]),pairwise([h,o,2*o,6*o,18*o,None])):
            mixed((a,b,(zero,2*u)))
        assert out['tested']+25==2*(sum(out.values())-out['tested'])
        grand+=out
        print('row',idx,sorted(out.items()),flush=True)
    print('All rows',sorted(grand.items()))
