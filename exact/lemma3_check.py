# Route check of Lemma 3: d2(g) (definition, k-scan) == lambda_1(nZ^3+Zg)^2 (certify.exe "one" mode)
# for random g of order n, including g not in the reduced domain. Usage: python lemma3_check.py EXE
import random, subprocess, sys
from math import gcd
random.seed(7)
def d2(n,g):
    return min(sum(min(k*x%n, n-k*x%n)**2 for x in g) for k in range(1,n))
cases=[]
while len(cases)<3000:
    n=random.randint(2,1024); g=[random.randrange(n) for _ in range(3)]
    if gcd(gcd(gcd(*g[:2]),g[2]),n)==1: cases.append((n,g))
args=[str(v) for n,g in cases for v in (n,*g)]
out=[]
for i in range(0,len(args),400):
    out+=subprocess.run([sys.argv[1],"one"]+args[i:i+400],capture_output=True,text=True).stdout.split()
assert len(out)==len(cases), "certify.exe returned %d answers" % len(out)
bad=[(c,o) for c,o in zip(cases,out) if d2(*c)!=int(o)]
print("checked",len(cases),"random (n,g); mismatches:",len(bad), bad[:3])
