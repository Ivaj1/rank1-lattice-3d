#include "../lattice3d.hlsl"
RWStructuredBuffer<float3> Out : register(u0);
[numthreads(64,1,1)]
void main(uint3 id : SV_DispatchThreadID)
{
    uint3 s = Pcg3d(uint3(id.x, 7u, 1u));
    Out[id.x] = Lattice3DSample(id.x & 63u, 6u, s) + Lattice3DSampleProgressive(id.x, 10u, s)
              + Lattice3DTent(Lattice3DSampleN(id.x % 100u, 100u, uint3(1, 27, 43), float3(0.1, 0.2, 0.3)));
}
