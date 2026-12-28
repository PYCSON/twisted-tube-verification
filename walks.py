"""Exact finite diagnostic of crossing groups. Unit mesh, widths 2..6.
All 13-step walks with first step positive, plus reflection, in both time orders.
Unit open wall cells have wall k+lambda, 0<lambda<1. All hits are affine.
Checks are performed at the level of step indices, with lambda eliminated.
"""
from itertools import product
from collections import Counter
from itertools import accumulate
if not __debug__:raise RuntimeError('Run with assertions')
def forest(x,n):
    # Match each up step to the return to its initial level, by a stack.
    matching=[]
    arcs=[]
    for i in range(len(x)-1):
        if x[i+1]>x[i]:
            matching.append(i)
        elif matching:
            a=matching.pop()
            assert x[a]==x[i+1]
            if max(x[a:i+2])<=x[a]+n:
                arcs.append((a,i+1))
    roots=[]
    mapping={}
    for a,b in sorted(arcs):
        if not roots or a>=roots[-1][1]:
            roots.append((a,b))
        A,B=roots[-1]
        assert A<=a<b<=B
        mapping[b-1]=(A,B)
    return roots,mapping

def test(x,n):
    count['walk-width']+=1
    used=[set(),set()]
    length=len(x)-1
    for rev in range(2):
        if rev: x=x[::-1]
        roots,which=forest(x,n)
        if rev:
            assert forward=={(length-b,length-a) for a,b in roots}
        else: forward=set(roots)
        # Enumerate crossings via consecutive wall hits, not via the forest.
        for k in range(min(x),max(x)-n):
            hits=[i for i in range(length) if min(x[i],x[i+1]) in (k,k+n)]
            seen=set()
            for i,j in zip(hits,hits[1:]):
                if (x[i],x[i+1],x[j],x[j+1])!=(k,k+1,k+n,k+n+1):continue
                count['crossings']+=1
                groups=Counter()
                for t in range(i+1,j):
                    if x[t+1]<x[t]:
                        groups[which[t]]+=2
                assert sum(groups.values())==j-i-n
                for (a,b),d in groups.items():
                    count['groups']+=1
                    assert (a,b) not in seen
                    seen.add((a,b))
                    v=x[a]
                    assert i<a<=j and k<v<=k+n
                    top=max(x[a:b+1])
                    pair=(length-b,length-a) if rev else (a,b)
                    if top-v<n:
                        used[rev].add(pair)
                        count['short-root']+=1
                    else:
                        count['full-height']+=1
                    if top<=k+n:
                        # The top at k+n is strictly below the upper wall.
                        assert b<=j and d==b-a
                        count['whole']+=1
                    else:
                        # First time of hitting k+n+lambda is j+lambda.
                        assert j<b and x.index(k+n+1,a,b+1)==j+1
                        assert d==j-a-(k+n-v)
                        count['partial']+=1
    assert not (used[0] & used[1])
count=Counter()
for tail in product((-1,1),repeat=12):
    y=tuple(accumulate((1,)+tail,initial=0))
    for n in range(2,7):
        test(y,n)
        test(tuple(-t for t in y),n)
assert count['walk-width']==2**13*5
print('All 13-step walks', sorted(count.items()))
