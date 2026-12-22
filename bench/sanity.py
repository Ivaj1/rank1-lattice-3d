# Sanity checks of the samplers used in bench3d.py (exact integer checks).
import numpy as np, importlib.util, sys
sys.argv=["x","1","1"]
src=open("bench3d.py").read().split("# ---------------------------------------------------------------- run")[0]
exec(src)
ok=True
for n in NS:
    X=sobol_owen(n,8)                                   # Owen scrambling keeps every 1D projection stratified
    for r in range(8):
        for d in range(3):
            if len(set((X[r,:,d]*n).astype(int)))!=n: ok=False; print("Owen 1D strat fail",n,d)
        m=int(np.log2(n)); a=m//2; b=m-a                 # dims 0,1 of Sobol: (0,m,2)-net, preserved by Owen
        cells=set(zip((X[r,:,0]*2**a).astype(int),(X[r,:,1]*2**b).astype(int)))
        if len(cells)!=n: ok=False; print("Owen 2D net fail",n)
    L=lattice_mmd(n,4)                                   # lattice: shifted copy of {k g/n}: differences are multiples of 1/n
    D=(L[:,1:,:]-L[:,:1,:])*n; frac=np.abs(D-np.round(D)).max()
    if frac>n*2**-23: ok=False; print("lattice not a shifted lattice",n,frac)
print("sanity:", "OK" if ok else "FAIL")
