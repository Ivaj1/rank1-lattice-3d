# Third route, no symmetry reduction at all: D3(n) = max over ALL g in Z_n^3 of d2(g), straight from the
# definition, numpy integer arithmetic. Also counts all maximisers in Z_n^3. Usage: python brute_small.py NMAX TABLE
import sys, numpy as np
nmax=int(sys.argv[1]); T={}
for l in open(sys.argv[2]):
    w=list(map(int,l.split())); T[w[0]]=w[1]
bad=0
for n in range(2,nmax+1):
    k=np.arange(1,n,dtype=np.int64)
    S=np.array([np.minimum(k*g%n, n-k*g%n)**2 for g in range(n)])     # S[g, k-1]
    best=0; cnt=0
    for g1 in range(n):
        A=S[g1][None,None,:]+S[:,None,:]+S[None,:,:]                    # [g2,g3,k]
        m=A.min(2); b=int(m.max())
        if b>best: best=b; cnt=0
        if b==best: cnt+=int((m==b).sum())
    ok = T.get(n)==best
    bad += not ok
    print(n,best,cnt,"OK" if ok else "MISMATCH")
print("ALL OK" if bad==0 else "%d MISMATCHES"%bad)
