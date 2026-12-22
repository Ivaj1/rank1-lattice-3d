# Search integer index-n sublattices M = BCC*T with T = sI + Omega(w) (a near-similarity) that have
# cyclic quotient Z^3/M; report n and d2 = n^2 * lambda1(M^*)^2 computed exactly from g.
from fractions import Fraction as Fr
from math import gcd
from itertools import product
import sys
B0=[[1,1,1],[1,1,-1],[1,-1,1]]
def mul(A,B): return [[sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
def det(B):
    (a,b,c),(d,e,f),(g,h,i)=B; return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
def minors_gcd(B):
    r=0
    for i1 in range(3):
        for i2 in range(i1+1,3):
            for j1 in range(3):
                for j2 in range(j1+1,3):
                    r=gcd(r,B[i1][j1]*B[i2][j2]-B[i1][j2]*B[i2][j1])
    return r
def adj(B):
    (a,b,c),(d,e,f),(g,h,i)=B
    return [[e*i-f*h, c*h-b*i, b*f-c*e],[f*g-d*i, a*i-c*g, c*d-a*f],[d*h-e*g, b*g-a*h, a*e-b*d]]
def d2(n,g):
    best=10**18
    for k in range(1,n):
        s=0
        for gi in g:
            x=k*gi%n; x=min(x,n-x); s+=x*x
        if s<best: best=s
    return best
def gen(B,n):
    A=adj(B); cols=[[A[r][c] for r in range(3)] for c in range(3)]
    for a in range(n):
        for b in range(n):
            cand=[(a*cols[0][r]+b*cols[1][r]+cols[2][r])%n for r in range(3)]
            if gcd(gcd(gcd(*cand[:2]),cand[2]),n)==1: return cand
            cand=[(cols[0][r]+a*cols[1][r]+b*cols[2][r])%n for r in range(3)]
            if gcd(gcd(gcd(*cand[:2]),cand[2]),n)==1: return cand
den=int(sys.argv[2]) if len(sys.argv)>2 else 4
seen={}
for a in range(1,int(sys.argv[1])):
    s=Fr(a,den)
    for w in product(range(-den,den+1),repeat=3):
        w=[Fr(x,den) for x in w]
        T=[[s,w[2],-w[1]],[-w[2],s,w[0]],[w[1],-w[0],s]]
        B=mul(B0,T)
        if any(x.denominator!=1 for r in B for x in r): continue
        B=[[int(x) for x in r] for r in B]
        n=abs(det(B))
        if n<2 or n>1024 or minors_gcd(B)!=1: continue
        if n in seen: continue
        g=gen(B,n); v=d2(n,g)
        seen[n]=(v,g,a,[str(x) for x in w])
for n in sorted(seen):
    v,g,a,w=seen[n]; print(n,v,"%.4f"%(v**3/n**4),g,"s=%d/%d"%(a,den),w)
