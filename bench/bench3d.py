# MEASUREMENT (not proof): per-pixel relative RMSE of 3D sample sets on three rendering-type integrands.
# Every estimator is randomised per pixel; RMSE is taken over P pixels x R randomisations against a
# per-pixel reference.  Usage: python bench3d.py [P R]   (single thread, ~1 GB peak)
import sys, numpy as np
from scipy.stats import qmc
P = int(sys.argv[1]) if len(sys.argv) > 1 else 48      # pixel configurations (geometry jittered per pixel)
R = int(sys.argv[2]) if len(sys.argv) > 2 else 48      # randomisations (shift / scramble) per pixel
SEED = int(sys.argv[3]) if len(sys.argv) > 3 else 20261222
NS = (16, 64, 256, 1024)
rng = np.random.default_rng(SEED)
M32 = np.uint64(0xFFFFFFFF)

# ---------------------------------------------------------------- integrands  f(X, p) , X: (..., 3) in [0,1)^3
def ray_sphere_block(P0, P1, C, r):
    """segment P0->P1 hits sphere (C,r)?  all arrays broadcast to (...,3)"""
    d = P1 - P0; f = P0 - C
    a = (d * d).sum(-1); b = 2 * (f * d).sum(-1); c = (f * f).sum(-1) - r * r
    disc = b * b - 4 * a * c
    sq = np.sqrt(np.maximum(disc, 0))
    t1 = (-b - sq) / (2 * a); t2 = (-b + sq) / (2 * a)
    return (disc > 0) & (t1 < 1) & (t2 > 0)

def fog(X, p):
    """single scattering in homogeneous fog: camera ray (dim 0 = distance), square area light (dims 1,2),
    sphere occluder casting a volumetric shadow (shadow edge)."""
    sig_t, sig_s, tmax = 0.6, 0.5, 4.0
    t = tmax * X[..., 0]
    dirn = np.array([1.0, 0.0, 0.0]) + np.array([0.0, p[0], p[1]]) * 0.15
    dirn = dirn / np.linalg.norm(dirn)
    S = t[..., None] * dirn                                            # scatter point
    L = np.stack([0.5 + 2.5 * X[..., 1], np.full(t.shape, 3.0), -1.25 + 2.5 * X[..., 2]], -1)
    C = np.array([1.8 + 0.4 * p[2], 1.5, 0.1 * p[3]])
    V = ~ray_sphere_block(S, L, C, 0.6)
    w = L - S; r2 = (w * w).sum(-1); cosl = w[..., 1] / np.sqrt(r2)
    return tmax * 6.25 * sig_s * np.exp(-sig_t * t) * V * np.exp(-sig_t * np.sqrt(r2)) * cosl / r2

def mblur(X, p):
    """direct light from a square area light (dims 0,1) at a floor point, occluded by a sphere that
    moves during the shutter (dim 2 = time): soft shadow + motion blur."""
    Pt = np.array([2.0 + 0.3 * p[0], 0.0, 0.3 * p[1]])
    L = np.stack([0.5 + 3 * X[..., 0], np.full(X.shape[:-1], 3.0), -1.5 + 3 * X[..., 1]], -1)
    tm = X[..., 2]
    C = np.stack([0.6 + 2.8 * tm, 1.4 + 0.2 * p[2] + 0 * tm, 0.2 * p[3] + 0 * tm], -1)
    V = ~ray_sphere_block(np.broadcast_to(Pt, L.shape), L, C, 0.55)
    w = L - Pt; r2 = (w * w).sum(-1); c = w[..., 1] / np.sqrt(r2)
    return 9.0 * V * c * c / r2

def smooth(X, p):
    """smooth, non-periodic 3D function (e.g. a smooth phase function x attenuation)."""
    x, y, z = X[..., 0], X[..., 1], X[..., 2]
    c = 0.5 + 0.2 * p[:3]
    return np.exp(-(3 * (x - c[0]) ** 2 + 2 * (y - c[1]) ** 2 + 4 * (z - c[2]) ** 2)) * (1 + 0.5 * np.cos(2 * np.pi * (x + y - z) + p[3]))

F = {"niebla+sombra": fog, "luz de area+motion blur": mblur, "suave 3D": smooth}

# ---------------------------------------------------------------- samplers: (R, n, 3) arrays
def rot_lattice(n, g, R):
    """exact emulation of lattice.hlsl: 0.32 fixed point, wrapping add of a 32-bit shift, keep 24 bits"""
    m = int(np.log2(n)); assert 1 << m == n
    k = np.arange(n, dtype=np.uint64)[:, None]
    base = ((k * np.array(g, dtype=np.uint64)[None, :]) << np.uint64(32 - m)) & M32     # (n,3)
    sh = rng.integers(0, 2**32, size=(R, 1, 3), dtype=np.uint64)
    u = (base[None] + sh) & M32
    return (u >> np.uint64(8)).astype(np.float64) / 16777216.0

GOPT = {16: (1, 2, 6), 64: (1, 7, 18), 256: (1, 12, 42), 1024: (1, 17, 111)}    # results/search_2_1024.txt
GODD = {16: (1, 3, 5), 64: (1, 5, 19), 256: (1, 37, 81), 1024: (1, 17, 111)}  # best with all g_i odd (results/search_pow2_coprime.txt)
def lattice_mmd(n, R): return rot_lattice(n, GOPT[n], R)
def lattice_odd(n, R): return rot_lattice(n, GODD[n], R)
def lattice_mmd_tent(n, R):
    X = lattice_odd(n, R); return 1 - np.abs(2 * X - 1)                           # baker's (tent) transform
def lattice_randg(n, R):
    out = []
    for _ in range(R):
        g = (1, int(rng.integers(1, n // 2) * 2 + 1), int(rng.integers(1, n // 2) * 2 + 1))
        out.append(rot_lattice(n, g, 1)[0])
    return np.array(out)

def reverse_bits32(x):
    x = ((x >> np.uint64(1)) & np.uint64(0x55555555)) | ((x & np.uint64(0x55555555)) << np.uint64(1))
    x = ((x >> np.uint64(2)) & np.uint64(0x33333333)) | ((x & np.uint64(0x33333333)) << np.uint64(2))
    x = ((x >> np.uint64(4)) & np.uint64(0x0F0F0F0F)) | ((x & np.uint64(0x0F0F0F0F)) << np.uint64(4))
    x = ((x >> np.uint64(8)) & np.uint64(0x00FF00FF)) | ((x & np.uint64(0x00FF00FF)) << np.uint64(8))
    return ((x >> np.uint64(16)) | (x << np.uint64(16))) & M32

def owen_hash(x, seed):
    """Burley 2020 (JCGT 9(4)) hash-based Owen scrambling, applied to bit-reversed value"""
    x = reverse_bits32(x)
    x = (x ^ (x * np.uint64(0x3d20adea))) & M32
    x = (x + seed) & M32
    x = (x * ((seed >> np.uint64(16)) | np.uint64(1))) & M32
    x = (x ^ (x * np.uint64(0x05526c56))) & M32
    x = (x ^ (x * np.uint64(0x53a22864))) & M32
    return reverse_bits32(x)

SOB = {n: np.round(qmc.Sobol(3, scramble=False).random(n) * 2.0**32).astype(np.uint64) for n in NS}
def sobol_owen(n, R):
    seeds = rng.integers(0, 2**32, size=(R, 1, 3), dtype=np.uint64)
    return (owen_hash(SOB[n][None], seeds) >> np.uint64(8)).astype(np.float64) / 16777216.0
def halton_scr(n, R): return np.array([qmc.Halton(3, scramble=True, rng=rng).random(n) for _ in range(R)])
PHI3 = 1.2207440846057596                                                  # x^4 = x + 1 (R3 sequence)
ALPHA = np.array([1 / PHI3, 1 / PHI3**2, 1 / PHI3**3])
def r3(n, R): return (rng.random((R, 1, 3)) + np.arange(1, n + 1)[None, :, None] * ALPHA) % 1.0
def white(n, R): return rng.random((R, n, 3))

S = {"blanco": white, "R3": r3, "Halton (scr)": halton_scr, "Sobol (Owen)": sobol_owen,
     "reticulo g azar": lattice_randg, "reticulo MMD": lattice_mmd, "reticulo MMD impar": lattice_odd, "reticulo impar+tent": lattice_mmd_tent}

# ---------------------------------------------------------------- run
pix = rng.uniform(-1, 1, size=(P, 4))
REFN = 2**20
res = {}; pp = {}
for fname, f in F.items():
    refs = []; referr = []
    for p in pix:     # reference: 4 independent Owen-scrambled Sobol sets of 2^20 points
        vals = [f(qmc.Sobol(3, scramble=True, rng=rng).random_base2(20), p).mean() for _ in range(4)]
        refs.append(np.mean(vals)); referr.append(np.std(vals, ddof=1) / 2)
    refs = np.array(refs); rel_referr = float(np.sqrt(np.mean((np.array(referr) / refs) ** 2)))
    print(f"[{fname}] reference relative error (rms over pixels, estimated) = {rel_referr:.1e}", flush=True)
    for n in NS:
        for sname, smp in S.items():
            se = []
            for i, p in enumerate(pix):
                X = smp(n, R)
                est = f(X, p).mean(1)
                se.append(((est - refs[i]) / refs[i]) ** 2)
            res[(fname, n, sname)] = float(np.sqrt(np.mean(se)))
            pp[(fname, n, sname)] = np.array(se).mean(1)          # per-pixel mean squared error
        print(f"  n={n} done", flush=True)
print(f"\nRelative RMSE (P={P} pixels x R={R} randomisations each, seed {SEED}; lower is better)")
for fname in F:
    print(f"\n### {fname}\n| n | " + " | ".join(S) + " |\n|---|" + "---|" * len(S))
    for n in NS:
        print(f"| {n} | " + " | ".join(f"{res[(fname, n, s)]:.2e}" for s in S) + " |")
    for n in NS:     # paired bootstrap over pixels: 90% interval of RMSE(sampler)/RMSE(Sobol Owen)
        b = np.random.default_rng(1).integers(0, P, size=(2000, P))
        txt = []
        for s_ in S:
            r = np.sqrt(pp[(fname, n, s_)][b].mean(1) / pp[(fname, n, "Sobol (Owen)")][b].mean(1))
            txt.append(f"{s_} {res[(fname, n, s_)] / res[(fname, n, 'Sobol (Owen)')]:.2f} [{np.quantile(r, .05):.2f},{np.quantile(r, .95):.2f}]")
        print(f"n={n} ratio vs Sobol(Owen) [90% bootstrap over pixels]: " + "; ".join(txt))
    print("ratio vs Sobol(Owen) at n=1024: " + ", ".join(f"{s} {res[(fname,1024,s)]/res[(fname,1024,'Sobol (Owen)')]:.2f}" for s in S))
