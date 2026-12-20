"""Summarize exact completion survival and Monte Carlo logs."""
from fractions import Fraction
from statistics import mean, stdev
from collections import defaultdict
import csv
with open("exact.csv") as f:
    data=defaultdict(list)
    for r in csv.DictReader(f):
        S=data[int(r["n"]),r["order"],int(r["rule"])]
        assert int(r["t"])==len(S)
        S.append(Fraction(int(r["numerator"]),int(r["denominator"])))
print("N, order, rule, exact success, decimal success, mean last viable time, first loss possible")
for key,S in data.items():
    n,order,rule=key
    assert 1==S[0] and len(S)==1+n*n and all(x>=y for x,y in zip(S,S[1:]))
    if rule==0:
        assert S[-1]==Fraction((6 if n==4 else 151200),2**((n-1)**2))
    print(*key,S[-1],"%.9g"%float(S[-1]),"%.4f"%float(sum(S[1:])),next((i for i,x in enumerate(S) if x<1),None))
print("N, order, rule, runs, successes, mean filled, SE, mean first forced (n^2+1 if absent), mean forced and accepted")
for n in (8,16,32):
    runs=defaultdict(list)
    with open(f"n{n}.csv") as f:
        for r in csv.DictReader(f):
            v=runs[r['order'],int(r['rule'])]
            assert int(r['trial'])==len(v)
            v.append(tuple(int(r[c]) for c in ('filled','first_forced','forced_accepted')))
    for key,v in runs.items():
        a,b,c=zip(*v)
        print(n,*key,len(a),a.count(n*n),*(f"{x:.3f}" for x in (mean(a),stdev(a)/len(a)**.5,mean(b),mean(c))))
print("N, hits in 500 starts in F-, F+, S-, S+, W-, W+")
counts=defaultdict(int)
with open("descent.csv") as f:
    for r in csv.DictReader(f):
        n=int(r["n"])
        h=int(r["first_hit"])
        assert (h>=0)==(int(r["final_squared_error"])==0) and -1<=h<=2048
        counts[n,r["space"],r["plateau"]]+=int(h>=0)
for n in sorted(set(k[0] for k in counts)):
    print(n,*(counts[n,m,v] for m in "FSW" for v in "01"))
print("Primary, fallback, hits, hits by 8 scans, mean scans, used fallback, exhausted 64 scans unsolved")
runs=defaultdict(list)
with open("switches.csv") as f:
    for r in csv.DictReader(f):
        runs[r["primary"],r["fallback"]].append(tuple(int(r[c]) for c in ("hit","scans","alternate_moves")))
for key,v in runs.items():
    assert len(v)==10000
    print(*key,sum(h for h,s,a in v),sum(h and s<=8 for h,s,a in v),round(mean(s for h,s,a in v),4),
          sum(a>0 for h,s,a in v),sum(s==64 and not h for h,s,a in v))
    if key[1]=="1":
        assert all(x[0]<=y[0] for x,y in zip(runs[key[0],"0"],v))
from collections import Counter
table=Counter((x[0],y[0]) for x,y in zip(runs["E","0"],runs["D","0"]))
assert table=={(0,0):5350,(1,1):2669,(1,0):985,(0,1):996}
print("Strict descent joint hits (e,d)",table)
rescues=Counter(d[0] for e,f,d in zip(runs["E","0"],runs["E","1"],runs["D","0"]) if f[0]>e[0])
assert rescues=={0:2,1:2}
print("Four rescues by switching from e to d. Already solved by d alone:",rescues[1],"Missed by both:",rescues[0])
assert data[8,"squares",1][9]==Fraction(15,16)
for name,t in (("squares",36),("rows",46),("triangle",52)):
    curve=data[8,name,1]
    assert max(i for i in range(1,len(curve)) if curve[i]<curve[i-1])==t
for name,t in zip(("rows","snake","squares","triangle","in","out"),(37,37,25,40,49,25)):
    curve=data[8,name,2]
    assert max(i for i in range(1,len(curve)) if curve[i]<curve[i-1])==t
with open("cross.csv") as f:
    for r in csv.DictReader(f):
        S=data[int(r["n"]),r["order"],int(r["rule"])]
        assert int(r["t"])==len(S)
        S.append(Fraction(int(r["numerator"]),int(r["denominator"])))
a,b=data[8,"cross",2],data[8,"arm",2]
assert len(a)==len(b)==65 and a[:57]==b[:57]
assert a[56]==Fraction(1604118,2097152)
assert a[57:]==[Fraction(1603223,2097152)]*8
assert b[57:]==[a[56]]*8 and b[-1]-a[-1]==Fraction(895,2097152)
print("Cross after visit 56, center first, arm first, gain:",a[56],a[-1],b[-1],b[-1]-a[-1])
