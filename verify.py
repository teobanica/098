"""Small exact checks. Python 3 standard library only."""
from itertools import product, combinations
from fractions import Fraction

def det(matrix):
    a=[list(r) for r in matrix]
    size=len(a)
    sign,prev=1,1
    for j in range(size-1):
        p=next((k for k in range(j,size) if a[k][j]),None)
        if p is None: return 0
        if p!=j:
            sign=-sign
            a[j],a[p]=a[p],a[j]
        for k in range(j+1,size):
            for l in range(j+1,size):
                z=a[j][j]*a[k][l]-a[k][j]*a[j][l]
                assert z%prev==0
                a[k][l]=z//prev
        prev=a[j][j]
    return sign*a[-1][-1]

def word(x,q=12):
    return [1-2*((x>>j)&1) for j in range(q)]
def sums(x,q=12):
    a=[word(i,q) for i in x]
    return [sum(u[j]*u[(j+t)%q] for j in range(q) for u in a) for t in range(q)]
def score(x):
    p=sums(x)
    assert all(v%4==0 for v in p)
    c=[v//4 for v in p]
    return sum(z*z for z in c[1:]),det([c[-j:]+c[:-j] for j in range(12)])
for words,want in [([7,107,107,691],(5,6,7096803630917,7142515200000)),
                   ([15,67,691,691],(7,6,6779695852800,6718464000000))]:
    e,d=score(words)
    vals=[]
    for i,j in product(range(4),range(12)):
        v=words[:]; v[i]^=1<<j
        vals.append(score(v))
    best=(e,min(k[0] for k in vals),d,max(k[1] for k in vals))
    assert best==want
    print(words,best)
parts=[{2,4,5,8,9,11},{4,6,10,11},{7,9,10,11}]
res=[48*(i==0)-a for i,a in enumerate(sums([sum(1<<j for j in s) for s in parts]))]
assert res==[12,0,0,0,4,0,-4,0,4,0,0,0]
assert [12+8*[2,-1,-1][k%3]//2-4*(-1)**k for k in range(12)]==[16,12,4,24,4,12]*2
assert all(sums([x])!=res for x in range(4096))
print('Checked all possible fourth words.')
def gram(a):
    return [[sum(x*y for x,y in zip(u,v)) for v in a] for u in a]
def tensor(a,b):
    return [[x*y for x in u for y in v] for u in a for v in b]
def Jminus(r):
    return [[1-2*(i==j) for j in range(r)] for i in range(r)]
B=tensor(Jminus(5),Jminus(4))
P=[[1]*20]+[[1]+[1 if (i-j)%19 in {x*x%19 for x in range(1,19)} else -1 for j in range(19)] for i in range(19)]
assert gram(P)==[[20*(i==j) for j in range(20)] for i in range(20)]
assert abs(det(B))<abs(det(P))==20**10
def errors(a):
    g=gram(a)
    return tuple(sum(abs(x)**p for i,r in enumerate(g) for j,x in enumerate(r) if i!=j) for p in (1,2))
for a in [B,[u+[z*sgn for z in u] for sgn,M in [(1,P),(-1,B)] for u in M]]:
    L,E=errors(a)
    for u in a:
        for i in range(len(u)):
            u[i]*=-1
            L1,E1=errors(a)
            assert L1>L and E1>E
            u[i]*=-1
print('Paley matrix, block determinants and all single flips verified.')

# Independently check the Hall tests by enumerating every 3 x 4 array.
def hall(a):
    n=len(a[0])
    for i,j in combinations(range(3),2):
        for sign in (-1,1):
            if sum(x*y==sign for x,y in zip(a[i],a[j]))>n//2: return False
    for x,y in product((-1,1),repeat=2):
        must=can=0
        for u,v,w in zip(*a):
            must+=u*v==x and u*w==y
            can+=u*v!=-x and u*w!=-y and v*w!=-x*y
        if must>n//4 or can<n//4: return False
    return True
def check_hall():
    legal=set()
    for a in product((-1,1),repeat=12):
        if all(sum(a[4*i+k]*a[4*j+k] for k in range(4))==0 for i,j in combinations(range(3),2)):
            for mask in range(4096):
                legal.add(tuple(x*((mask>>i)&1) for i,x in enumerate(a)))
    for a in product((-1,0,1),repeat=12):
        assert hall([a[:4],a[4:8],a[8:]])==(a in legal)
check_hall()
print('All 3 x 4 partial sign matrices verified.')

# Direct probability recursion for an 8 x 8 row sweep, pruning precisely
# when the resulting partial matrix has no extension in the dephased tree.
def sweep():
    n=8
    rows=[(1,)+z for z in product((-1,1),repeat=7) if sum(z)==-1]
    def orth(a,b): return sum(x*y for x,y in zip(a,b))==0
    def nextrows(h):
        if len(h)==8: return ()
        return tuple(v for v in rows if all(orth(v,u) for u in h))
    def scores(h,options,mass):
        if len(h)==n: return [mass]
        result=[]
        for row in options:
            child=h+(row,)
            choices=nextrows(child)
            if len(child)+len(choices)<n: continue
            b,c=mass
            for j in range(1,n):
                wrong=row[:j]+(-row[j],)+(0,)*(7-j)
                pairs=all(abs(sum(x*y for x,y in zip(wrong,u)))<=7-j for u in h)
                pairs=pairs and all(abs(sum(u[k]*u[j] for u in h+(wrong,)))<=n-len(child) for k in range(j))
                if not pairs: continue
                b//=2
                if any(not hall((wrong,u,v)) for u,v in combinations(h,2)): continue
                cols=list(zip(*(h+(wrong,))))
                if any(not hall([z+(0,)*(n-len(child)) for z in (cols[j],cols[k],cols[l])])
                       for k,l in combinations(range(j),2)):continue
                c//=2
            result+=scores(child,choices,(b,c))
        return result
    den=2**49
    v=scores(((1,)*8,),rows,(den,den))
    assert len(v)==151200
    output=[Fraction(sum(t),den) for t in zip(*v)]
    assert output==[Fraction(3411,65536),Fraction(2033,2048)]
    print("Independent row probabilities",output)
if __name__=="__main__":
    import sys
    if "--sweep" in sys.argv: sweep()

# Compare specified moves and verify sweep counts on bit-reversed Walsh matrices.
assert score([7^2,107,107,691])[1]==7142515200000
assert score([15,67,691^1,691])[0]==6
for k in range(2,8):
    n=2**k
    a=[int(format(i,'0%db'%k)[::-1],2) for i in range(n)]
    h=[sum((((j&x).bit_count())&1)<<j for j in range(n)) for x in a]
    counts=[max([0]+[l for j in range(i) for l in range(1,n//2+1)
                     if ((u^h[j])>>(n-l)) in (0,(1<<l)-1)]) for i,u in enumerate(h)]
    free=sum(j<n-counts[i] and i<n-counts[j] for i,j in product(range(n),repeat=2))
    assert 9*free==4*n*n+6*k+5
print("Walsh counts through order 128 verified.")
