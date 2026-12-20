from fractions import Fraction
from math import lgamma, log, pi, comb
import itertools
q=12
def word(n): return [-1 if (n>>j)&1 else 1 for j in range(q)]
def P(a,t): return sum(a[j]*a[(j+t)%q] for j in range(q))
def det_int(M):
    M=[[Fraction(x) for x in r] for r in M]; n=len(M); d=Fraction(1)
    for c in range(n):
        p=next((r for r in range(c,n) if M[r][c]!=0),None)
        if p is None: return 0
        if p!=c: M[c],M[p]=M[p],M[c]; d=-d
        d*=M[c][c]
        for r in range(c+1,n):
            f=M[r][c]/M[c][c]
            for k in range(c,n): M[r][k]-=f*M[c][k]
    return d
def score(ws):
    A=[word(n) for n in ws]
    u=[sum(P(a,t) for a in A) for t in range(q)]
    assert all(x%4==0 for x in u); u=[x//4 for x in u]
    e=sum(x*x for x in u[1:])
    C=[[u[(j-i)%q] for j in range(q)] for i in range(q)]
    return e, det_int(C)
for ws in [(7,107,107,691),(15,67,691,691)]:
    e,d=score(ws); es=[];ds=[]
    for r in range(4):
        for j in range(q):
            w=list(ws); w[r]^=1<<j; e2,d2=score(w); es.append(e2); ds.append(d2)
    print(ws,e,min(es),d,max(ds))
# Prop 10.1
neg=[{2,4,5,8,9,11},{4,6,10,11},{7,9,10,11}]
W=[[-1 if j in s else 1 for j in range(q)] for s in neg]
req=[48*(t==0)-sum(P(a,t) for a in W) for t in range(q)]
print("required autocorrelation",req)
import cmath
pw=[round(sum(req[t]*cmath.exp(2j*cmath.pi*t*k/q) for t in range(q)).real,6) for k in range(q)]
print("powers",pw)
ok=[a for a in itertools.product([1,-1],repeat=q) if all(P(a,t)==req[t] for t in range(q))]
print("fourth words realizing it:",len(ok))
# Thm 1.1 for m=4: exact count via n_tau = N/8 + c*chi
def lB4(N):
    tot=0.0; terms=[]
    k=N/8
    c=-k
    while c<=k+1e-9:
        a=k+c; b=k-c
        terms.append(lgamma(N+1)-4*lgamma(a+1)-4*lgamma(b+1)); c+=1
    mx=max(terms); s=sum(2.718281828459045**(t-mx) for t in terms)
    return N*log(2)+mx+log(s)
for N in [400,2000,8000,20000]:
    pred=4*N*log(2)+9*log(2)-3*log(2*pi*N)
    print("m=4 N=%d ratio exact/predicted = %.5f"%(N,2.718281828459045**(lB4(N)-pred)))
