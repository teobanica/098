"""Elimination for Section 5 and the earlier decoder from version 5. A zero is an unassigned sign.
Use completions(rows) on a small square. This demonstration prioritizes
clarity over practical speed at large sizes.
"""
from fractions import Fraction
from itertools import combinations, product
from math import ceil

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def unfinished(h):
    return [i for i,v in enumerate(h) if 0 in v]

def system(h,i):
    """Eliminate the orthogonality equations of row i vs. finished rows."""
    n=len(h)
    v=h[i]
    holes=[j for j,x in enumerate(v) if not x]
    matrix=[[Fraction(row[j]) for j in holes]+[Fraction(-dot(row,v))]
            for row in h if 0 not in row]
    pivots=[]
    for j in range(len(holes)):
        k=len(pivots)
        p=next((r for r in range(k,len(matrix)) if matrix[r][j]),None)
        if p is None: continue
        matrix[k],matrix[p]=matrix[p],matrix[k]
        lead=matrix[k][j]
        matrix[k]=[x/lead for x in matrix[k]]
        for r,row in enumerate(matrix):
            if r!=k and row[j]:
                matrix[r]=[x-row[j]*y for x,y in zip(row,matrix[k])]
        pivots.append(j)
    free=[j for j in range(len(holes)) if j not in pivots]
    if any(row[-1] for row in matrix[len(pivots):]):return None
    if n*len(free)>len(unfinished(h))*len(holes):return None
    return holes,free,pivots,matrix

def extend(h,i,sys):
    if sys is None: return
    holes,free,pivots,matrix=sys
    for signs in product((-1,1),repeat=len(free)):
        v=list(h[i])
        for j,s in zip(free,signs):v[holes[j]]=s
        for j,row in zip(pivots,matrix):
            x=row[-1]-sum(row[l]*v[holes[l]] for l in free)
            if abs(x)!=1:break
            v[holes[j]]=int(x)
        else:
            yield h[:i]+(tuple(v),)+h[i+1:]

def anchors(h,indices):
    if not indices:
        yield h
        return
    i=indices[0]
    for v in extend(h,i,system(h,i)):
        yield from anchors(v,indices[1:])

def finish(h,K):
    """Use every full-rank system and leave the other rows for later."""
    while True:
        for i in unfinished(h):
            if h[i].count(0)>K:continue
            sys=system(h,i)
            if sys is None:return None
            if sys[1]:continue
            h=next(extend(h,i,sys),None)
            if h is None:return None
            break
        else:return h

def valid(h):
    return all(not dot(a,b) for a,b in combinations(h,2))

def completions(rows):
    h=tuple(tuple(v) for v in rows)
    n=len(h)
    if n==0 or any(len(v)!=n or set(v)-{-1,0,1} for v in h):
        raise ValueError("Expected a square with entries -1, 0, 1")
    if not valid([v for v in h if 0 not in v]):return set()
    k=[v.count(0) for v in h]
    c=max(Fraction(1),Fraction(sum(k),n))
    states={h}
    K=1
    while True:
        nxt=set()
        for state in states:
            R=unfinished(state)
            r=len(R)
            a=Fraction(r*K,n)
            M=0
            if a>=1:
                log=0
                while (1<<log)<8*a*a:log+=1
                M=ceil(a)*log
            # Repeated draws add no constraints. Enumerate their distinct
            # subsets, including smaller ones at a relaxed cutoff.
            for l in range(min(r,M)+1):
                for indices in combinations(R,l):
                    if r*sum(k[i] for i in indices)>4*M*c*n:continue
                    for y in anchors(state,indices):
                        z=finish(y,K)
                        if z is None:continue
                        if 4*K*sum(k[i]<=K for i in unfinished(z))<=n:nxt.add(z)
        states=nxt
        if K>=n:break
        K*=2
    return {z for z in states if not unfinished(z) and valid(z)}

def brute(h):
    holes=[(i,j) for i,r in enumerate(h) for j,x in enumerate(r) if x==0]
    ans=set()
    for vals in product((-1,1),repeat=len(holes)):
        y=list(map(list,h))
        for (i,j),x in zip(holes,vals):y[i][j]=x
        if valid(y):ans.add(tuple(map(tuple,y)))
    return ans

if __name__=="__main__":
    from random import Random
    rng=Random(314159)
    for n in (4,8):
        h=[[(-1)**((i&j).bit_count()) for j in range(n)] for i in range(n)]
        for t in range(n+3):
            y=[list(row) for row in h]
            for z in rng.sample(range(n*n),t):y[z//n][z%n]=0
            assert completions(y)==brute(y)
            if t<n:assert len(completions(y))==1
        y=[row[:] for row in h]
        for i in range(n):y[i][i]=0
        assert completions(y)==brute(y)
        y=[row[:] for row in h]
        y[0]=[0]*n
        assert len(completions(y))==2
        y[1]=[0]*n
        assert len(completions(y))==8
    assert len(completions([[0]*4 for _ in range(4)]))==768
    assert not completions([[1]*4 for _ in range(4)])
    print("Erasure checks passed.")
