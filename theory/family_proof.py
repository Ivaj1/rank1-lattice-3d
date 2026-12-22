# Symbolic verification of the identities used in PROOF.md, Theorem 2 (family n = 4s^3+3s).
import sympy as sp
s=sp.symbols('s',positive=True,integer=True)
n=4*s**3+3*s; a=2*s**2+s+1; b=2*s**2-s+1
g=sp.Matrix([1,a,b])
print("a*b - 1 - s*n =",sp.expand(a*b-1-s*n))                    # a*b == 1 mod n
print("a^2 - b - (s+1)*n... a^2-b =",sp.factor(sp.expand(a**2-b)), " /n =",sp.simplify((a**2-b)/n))
print("1+a+b =",sp.factor(1+a+b), " 1+a+b-n... ")
u1=s*sp.Matrix([2,2*s-1,-(2*s+1)])
u2=s*sp.Matrix([2*s-1,-(2*s+1),2])
# u1 = 2s*g - n*z1, u2 = (2s*a)*g - n*z2  (membership in L' = nZ^3 + Zg)
z1=(2*s*g-u1)/n; print("z1 =",sp.simplify(z1.T))
B=sp.Matrix.hstack(u1,u2,g).T
print("det[u1;u2;g] =",sp.factor(B.det()), " n^2 =",sp.factor(n**2))
G=sp.simplify(B*B.T); print("Gram =",sp.factor(G))
# Decompose Q(x)= |x1 u1 + x2 u2 + x3 g|^2
x1,x2,x3=sp.symbols('x1 x2 x3')
X=sp.Matrix([x1,x2,x3]); Q=sp.expand((X.T*G*X)[0])
print("Q =",sp.collect(Q,[x1,x2,x3]))
