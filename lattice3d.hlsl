// lattice3d.hlsl -- 3D rank-1 lattice samples with maximal minimum distance (see README.md / PROOF.md)
//
//   x_k = frac( k * g / n + shift ),  k = 0 .. n-1,  n = 2^log2n  (4 .. 1024)
//
// Integer-only up to the final conversion: (k*g mod n)/n is formed as a 0.32 fixed-point number by a
// shift, the per-pixel random shift is added with a wrapping 32-bit add (= Cranley-Patterson rotation
// mod 1), and the top 24 bits are converted to float (exact, result in [0,1)).
//
// Two generator tables:
//   LATTICE3D_ODD = 1 (default): best minimum distance among g with every coordinate odd, so each
//                   1D projection is n distinct, evenly spaced values (stratified per axis).
//   LATTICE3D_ODD = 0         : best minimum distance among all g (exhaustively certified optimum);
//                   for some n a coordinate is even and that axis then has only n/2 or n/4 distinct values.
// For n = 1024 both tables give the same g = (1,17,111).

#ifndef LATTICE3D_ODD
#define LATTICE3D_ODD 1
#endif

uint3 Lattice3DGenerator(uint log2n)            // log2n in [2, 10]
{
#if LATTICE3D_ODD
    // squared min. distance (units 1/n^2):    3     11    35     91   251    731   1811   4748  12288
    static const uint3 G[9] = { uint3(1,1,1), uint3(1,1,3), uint3(1,3,5), uint3(1,3,9), uint3(1,5,19),
                                uint3(1,9,41), uint3(1,37,81), uint3(1,21,161), uint3(1,17,111) };
#else
    // squared min. distance = D3(n):          6     16    36    104   278    740   1856   4846  12288
    static const uint3 G[9] = { uint3(1,1,2), uint3(1,2,4), uint3(1,2,6), uint3(1,3,12), uint3(1,7,18),
                                uint3(1,10,26), uint3(1,12,42), uint3(1,37,178), uint3(1,17,111) };
#endif
    return G[clamp(log2n, 2u, 10u) - 2u];
}

// Sample k (0 <= k < n) of the n = 2^log2n point lattice, rotated by a 32-bit-per-axis shift.
float3 Lattice3DSample(uint k, uint log2n, uint3 shift)
{
    uint3 u = ((k * Lattice3DGenerator(log2n)) << (32u - log2n)) + shift;   // wraps mod 2^32 = mod 1
    return float3(u >> 8u) * (1.0 / 16777216.0);                             // 24 bits -> [0,1)
}

// Progressive order: the first 2^j samples (j <= log2n) are themselves a rank-1 lattice with 2^j points
// (generator g mod 2^j). Use this when a pixel accumulates one sample per frame (TAA / progressive).
float3 Lattice3DSampleProgressive(uint i, uint log2n, uint3 shift)
{
    uint k = reversebits(i) >> (32u - log2n);                                // radical inverse of i in base 2
    return Lattice3DSample(k, log2n, shift);
}

// Generic n (not a power of two) and your own generator g (e.g. from results/search_2_1024.txt).
// Float version: exact while k*g_i < 2^32 and n < 2^24.
float3 Lattice3DSampleN(uint k, uint n, uint3 g, float3 shift01)
{
    return frac(float3((k * g) % n) / float(n) + shift01);
}

// Optional "tent" (baker's) transform: makes a non-periodic smooth integrand behave as periodic,
// which is what lattices like. Apply to the sample before using it. Cheap; helps for smooth integrands.
float3 Lattice3DTent(float3 x) { return 1.0 - abs(2.0 * x - 1.0); }

// Per-pixel shift: PCG3D hash (Jarzynski & Olano 2020). Use e.g. Pcg3d(uint3(pixel.xy, seed)).
// Use a different seed for every independent 3D block of dimensions (bounce, light, ...).
uint3 Pcg3d(uint3 v)
{
    v = v * 1664525u + 1013904223u;
    v.x += v.y * v.z; v.y += v.z * v.x; v.z += v.x * v.y;
    v ^= v >> 16u;
    v.x += v.y * v.z; v.y += v.z * v.x; v.z += v.x * v.y;
    return v;
}

/* Example (fragment / compute shader, n = 64 samples per pixel in one frame):

    uint3 shift = Pcg3d(uint3(pixel.xy, frameSeed));
    float3 sum = 0;
    [loop] for (uint k = 0; k < 64; ++k)
    {
        float3 u = Lattice3DSample(k, 6u, shift);   // u.x: distance along ray, u.yz: point on light, ...
        sum += Integrand(u);
    }
    float3 estimate = sum / 64.0;
*/
