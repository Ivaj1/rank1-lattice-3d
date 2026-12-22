# Second route for the algebra in PROOF.md, Theorem 1 (exact integers, sympy).
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
Gb=sp.Matrix([[3,1,1],[1,3,-1],[1,-1,3]])         # Gram of BCC0 = {x in Z^3 : x1=x2=x3 mod 2}, basis (1,1,1),(1,1,-1),(1,-1,1)
B=sp.Matrix([[1,1,1],[1,1,-1],[1,-1,1]]); assert B*B.T==Gb
print("det G_bcc =",Gb.det(),"  SNF =",smith_normal_form(Gb,domain=sp.ZZ).diagonal())
Gf=sp.Matrix([[2,1,1],[1,2,1],[1,1,2]])
print("FCC Gram det =",Gf.det(),"  dual of FCC similar to BCC: 4*Gf^-1 =",(4*Gf.inv()).tolist(), " (Gram of BCC in another basis; det",(4*Gf.inv()).det(),")")
print("SNF of Z^3/BCC0 (basis matrix) =",smith_normal_form(B,domain=sp.ZZ).diagonal(),"-> Z2 x Z2, not cyclic")
# vectors of norm 3 in Z^3 all lie in BCC0
import itertools
v3=[v for v in itertools.product(range(-2,3),repeat=3) if sum(x*x for x in v)==3]
print("norm-3 vectors of Z^3:",len(v3),"all in BCC0:",all(v[0]%2==v[1]%2==v[2]%2 for v in v3))
