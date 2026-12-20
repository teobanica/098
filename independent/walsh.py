def bitrev_walsh(k):
    N=1<<k
    def digs(x): return [(x>>(k-1-l))&1 for l in range(k)]  # most significant first
    H=[[0]*N for _ in range(N)]
    for i in range(N):
        di=digs(i)
        for j in range(N):
            dj=digs(j)
            H[i][j]=(-1)**sum(di[k-1-l]*dj[l] for l in range(k))
    return H
def coins_rowsweep(H):
    N=len(H); free=0
    for i in range(N):
        for j in range(N):
            forced=False
            for k in range(i):   # row pairs with earlier rows: products known on columns <=j
                prods=[H[i][c]*H[k][c] for c in range(j)]
                wrong=-H[i][j]*H[k][j]
                if prods.count(wrong)>=N//2: forced=True;break
            if not forced:
                for c2 in range(j):  # column pairs with earlier columns: known rows <= i
                    prods=[H[r][j]*H[r][c2] for r in range(i)]
                    wrong=-H[i][j]*H[i][c2]
                    if prods.count(wrong)>=N//2: forced=True;break
            free+= not forced
    return free
for k in range(2,6):
    N=1<<k; print(N, coins_rowsweep(bitrev_walsh(k)), (4*N*N+6*k+5)//9)
E=[1280, 1560, 1824, 2072, 2112, 2200, 2336, 2520, 2848, 2872, 2976, 2968, 2880, 2904, 2976, 3032, 3104, 3448, 3424, 3480, 3552, 3608, 3488, 3544, 3648, 3672, 4032, 3864, 3904, 3992, 3936, 3992, 3872, 3928, 3968, 3896, 4128, 4216, 4224, 4216, 4192, 4280, 4224, 4504, 4672, 4696, 4736, 4696, 4640, 4568, 4672, 4728, 4928, 5016, 5152, 5080, 5088, 4984, 4960, 4856, 4832, 4856, 4864, 4984, 5056, 5048, 4992, 4984, 4960, 4984, 5056, 5016, 4960, 4952, 4864, 4824, 4896, 4760, 4928, 4920, 4960, 4920, 4896, 4920, 4928, 5048, 4992, 4920, 4992, 4920, 4928, 4824, 4896, 4888, 4992, 4888, 4832, 4632, 4672, 4632, 4608, 4632, 4512, 4408, 4480, 4376, 4384, 4568, 4480, 4344, 4320, 4312, 4320, 4376, 4352, 4248, 4064, 3928, 3872, 3864, 3904, 3800, 3744, 3672, 3488, 3384, 3264, 3128, 3200, 3128, 3072, 2936, 2880, 2840, 2848, 2808, 2752, 2616, 2528, 2360, 2304, 2200, 2240, 2200, 2144, 2104, 1984, 1880, 1760, 1656, 1568, 1528, 1536, 1432, 1312, 1272, 1120, 1048, 928, 792, 768, 728, 672, 600, 512, 408, 288, 152, 0]
pk=E.index(max(E)); back=next(i for i in range(1,len(E)) if E[i]<=E[0]); print("peak at",pk,"first flip back at or below the start",back,"energy",E[back], "len",len(E)-1)
