"""Integer checks for the new examples and the three small sweep bounds.
Run from the directory of the scripts. No packages are required."""
from itertools import combinations
from fractions import Fraction
from math import comb

def walsh(n):
    return [[(-1)**((i&j).bit_count()) for j in range(n)] for i in range(n)]
def dp(n):
    B=sum(n//max(1,2*(n//(2*l))) for l in range(1,n+1))
    terms=[]
    q=1
    while q<n:
        D=[0,0]
        for h in range(2,n-n//(2*q)+1):
            t=n//(h+h%2)
            D.append(t//q-t//(2*q)+max(D[a]+D[h-a] for a in range(1,h)))
        terms.append(D[-1])
        q*=2
    return B,terms,B-sum(terms)
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def Jminus(n):
    return [[1-2*(i==j) for j in range(n)] for i in range(n)]
B=[[x*y for x in v for y in u] for v in Jminus(5) for u in Jminus(4)]
P=[[1]*20]+[[1]+[1 if (i-j)%19 in {x*x%19 for x in range(1,19)} else -1 for j in range(19)] for i in range(19)]
def energy(a):
    return 2*sum(dot(x,y)**2 for x,y in combinations(a,2))
def escape():
    a=[row[:] for row in B]
    points=[energy(a)]
    for v,w in zip(a,P):
        s=1 if dot(v,w)>=0 else -1
        for j,y in enumerate(w):
            if v[j]!=s*y:
                v[j]*=-1
                points.append(energy(a))
    assert points[0]==1280 and points[-1]==0
    return points
def gs(words):
    q=len(words[0])
    order=[[0,1,2,3],[1,0,3,2],[2,3,0,1],[3,2,1,0]]
    signs=[[1,1,1,1],[-1,1,-1,1],[-1,1,1,-1],[-1,-1,1,1]]
    def cell(i,j):
        a,u=divmod(i,q)
        b,v=divmod(j,q)
        l=v-u if a==b else -1-u-v if a==0 or b==0 else v+u+1
        return signs[a][b]*words[order[a][b]][l%q]
    return [[cell(i,j) for j in range(4*q)] for i in range(4*q)]
words=[[1,1,1],[1,1,-1],[1,-1,1],[-1,1,1]]
def sample(n):
    h=walsh(n)
    J=[i for i in range(n) if (i&3).bit_count()%2==0]
    for j in J:
        h[0][j]=h[j][0]=0
    h[3][3]=0
    return h
def check_cross(n):
    from recovery import completions
    h=sample(n)
    assert completions(h)=={tuple(map(tuple,walsh(n)))}
    h[0][0]=-1
    assert not completions(h)
    # Check every triple involving the changed row by exhaustive assignment.
    # This board is symmetric, so the same check covers column triples.
    from itertools import product
    for i,j in combinations(range(1,n),2):
        a=[h[k][:] for k in (0,i,j)]
        free=[(k,l) for k,row in enumerate(a) for l,x in enumerate(row) if not x]
        for signs in product([-1,1],repeat=len(free)):
            for (k,l),x in zip(free,signs):a[k][l]=x
            if energy(a)==0:break
        else:raise AssertionError((i,j))
if __name__=="__main__":
    for n,m in [(4,9),(8,31),(16,117)]:
        print(n,dp(n))
        assert dp(n)[-1]==m
    v=escape()
    assert (len(v)-1,max(v),v.index(max(v)))==(168,5152,54)
    print("B to P, moves and maximum:",len(v)-1,max(v))
    print("Energy along this path:",v)
    assert not energy(gs(words))
    assert energy(gs([[1,1,-1]]+words[1:]))==384
    for n in (8,16):
        check_cross(n)
    print("Word array and cross checks passed.")

