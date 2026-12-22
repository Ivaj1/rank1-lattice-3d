# Family n = 4m^3 - m.  M = row span of B (index n in Z^3, cyclic quotient), g = generator of n*M^dual.
# d2 computed directly from the definition (k-scan, exact integers).
import sys
from math import gcd
def d2(n,g):
    best=None
    for k in range(1,n):
        s=0
        for gi in g:
            x=k*gi%n; x=min(x,n-x); s+=x*x
        best=s if best is None or s<best else best
    return best
def adj(B):
    (a,b,c),(d,e,f),(g,h,i)=B
    return [[e*i-f*h, c*h-b*i, b*f-c*e],[f*g-d*i, a*i-c*g, c*d-a*f],[d*h-e*g, b*g-a*h, a*e-b*d]]
D={}
try:
    for l in open("results/search_2_1024.txt"):
        w=list(map(int,l.split())); D[w[0]]=w[1]
except FileNotFoundError: pass
for m in range(1,int(sys.argv[1]) if len(sys.argv)>1 else 8):
    B=[[m+1,m,m],[m,m+1,-m],[m,-m,m]]
    n=4*m**3-m
    A=adj(B)              # B*A = det*I, det = -(4m^3-m)
    cols=[[A[r][c] for r in range(3)] for c in range(3)]   # B*col == 0 mod n
    g=None
    for a in range(n):
        for b in range(3):
            cand=[(a*cols[0][r]+cols[1][r]+b*cols[2][r])%n for r in range(3)]
            if gcd(gcd(gcd(*cand[:2]),cand[2]),n)==1: g=cand; break
        if g: break
    assert all(sum(B[i][j]*g[j] for j in range(3))%n==0 for i in range(3))
    assert gcd(gcd(gcd(g[0],g[1]),g[2]),n)==1
    v=d2(n,g)
    print(m,n,g,v,8*m**4-8*m**3+3*m**2, "D3=",D.get(n), "ratio %.4f"%(v**3/n**4))
