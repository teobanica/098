"""Deterministic short-list algorithm, Section 5. Python 3.10+.
The field has size M, the smallest power of two at least N.
No random bits or numerical tolerances are used.
"""
from fractions import Fraction
from itertools import product
from recovery import system, extend, valid, unfinished, brute

def remainder(x,y):
    while x.bit_length()>=y.bit_length():
        x ^= y << (x.bit_length()-y.bit_length())
    return x

def modulus(m):
    # m is the order, represented by x^log2(m) in binary.
    degree=m.bit_length()-1
    for f in range(m+1,2*m,2):
        if all(remainder(f,g) for g in range(2,1<<(degree//2+1))):
            return f
    raise AssertionError("no irreducible polynomial")

def multiplication(m):
    f=modulus(m)
    def mul(a,b):
        x=0
        while a:
            if a&1:x^=b
            b<<=1
            a>>=1
        return remainder(x,f)
    table=[[mul(a,b) for a in range(m)] for b in range(m)]
    assert all(len(set(row))==m for row in table[1:])
    return table

def values(coeff,table,n):
    def val(i):
        z=0
        for a in coeff:z=table[i][z]^a
        return z
    return tuple(val(i) for i in range(n))

def schedules(holes):
    n=len(holes)
    m=max(2,1<<(n-1).bit_length())
    table=multiplication(m)
    active=[i for i in range(n) if holes[i]]
    seen=set()
    for c in product(range(m),repeat=5):
        val=values(c,table,n)
        idx=tuple(sorted(active,key=lambda i:val[i]*holes[i]))
        if idx in seen:continue
        seen.add(idx)
        yield idx

def shortlist(rows):
    h=tuple(tuple(v) for v in rows)
    n=len(h)
    if n==0 or any(len(v)!=n or set(v)-{-1,0,1} for v in h):
        raise ValueError("Expected a square with entries -1, 0, 1")
    if not valid([v for v in h if 0 not in v]):return set()
    k=[row.count(0) for row in h]
    budget=int(20*max(1,Fraction(sum(k),n))**2)
    answers=set()
    # Permanent failures invalidate a path. If nothing hits the cost cutoff,
    # even the first schedule is exhaustive.
    for order in schedules(k):
        states=[(h,0)]
        cut=False
        for i in order:
            new=[]
            for state,used in states:
                eq=system(state,i)
                if eq is None:continue
                bill=used+len(eq[1])
                if bill>budget:
                    cut=True
                    continue
                new.extend((a,bill) for a in extend(state,i,eq))
            states=new
        answers.update(a for a,_ in states if valid(a))
        if not cut:break
    return answers

def lottery_bill(H,h):
    """Exact mean cost on one completion, for small active sets."""
    from functools import lru_cache
    @lru_cache(None)
    def rec(state):
        active=unfinished(state)
        if not active:return 0
        w={i:Fraction(1,state[i].count(0)) for i in active}
        z=0
        for i,p in w.items():
            eq=system(state,i)
            assert eq is not None
            y=state[:i]+(tuple(H[i]),)+state[i+1:]
            z+=p*(len(eq[1])+rec(y))
        return z/sum(w.values())
    return rec(tuple(map(tuple,h)))

if __name__=="__main__":
    from examples import walsh,sample
    from random import Random
    for m in (2,4,8,16,32):
        table=multiplication(m)
        if m<=8:
            d=min(5,m)
            assert len({values(c,table,d) for c in product(range(m),repeat=d)})==m**d
    rng=Random(314159)
    for n in (4,8):
        H=walsh(n)
        for t in range(n+4):
            h=[r[:] for r in H]
            for a in rng.sample(range(n*n),t):h[a//n][a%n]=0
            assert shortlist(h)==brute(h)
            assert lottery_bill(H,h)<=2*Fraction(t,n)**2
    for n in (8,16):
        h=sample(n)
        assert len(shortlist(h))==1
        h[0][0]=-1
        assert not shortlist(h)
    H=walsh(8)
    h=[r[:] for r in H]
    h[0]=[0]*8
    h[1][0]=0
    assert lottery_bill(H,h)==Fraction(10,9)
    h[1]=[0 if z<0 else z for z in H[1]]
    assert len(shortlist(h))==4
    assert len(shortlist([[0]*4 for _ in range(4)]))==768
    print("Finite field, row orders, exact bills and list decoder checks passed.")

