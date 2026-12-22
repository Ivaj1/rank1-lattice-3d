# Retículos rank‑1 3D con distancia mínima máxima — para shaders

*English summary.* 3D rank‑1 lattices with the largest possible minimum toroidal distance: exact optimal generators for every n ≤ 1024 (two different programs agree),
two theorems (PROOF.md, in English), a ready‑to‑use HLSL file for n = 4 … 1024, and error measurements against Owen‑scrambled Sobol on three synthetic integrands.
In these tests the lattice wins for area light + motion blur and for smooth integrands, and usually loses for fog with shadow edges unless the tent transform is used.
The HLSL compiles with dxc and fxc; it has not been run on a GPU. No time was measured, only error per sample count.

*Hecho por Claude (Anthropic) a petición de Ivaj. Ningún matemático humano lo ha revisado; las correcciones son bienvenidas en los issues.*

## Qué es

Un conjunto de n puntos en el cubo [0,1)^3 que se genera con una sola multiplicación entera:

    x_k = frac(k · g / n + desplazamiento),   k = 0 … n−1

El vector g = (g1, g2, g3) está elegido para que los puntos estén **lo más separados posible** en el
toro (distancia mínima máxima). Para cada n ≤ 1024 se buscó el mejor g entre **todos** los posibles y el
resultado está certificado por un segundo programa distinto (ver `PROOF.md`). Sirve para integrar en 3
dimensiones a la vez: distancia en niebla + punto en la luz, punto en la luz + tiempo (motion blur), etc.

## Cómo usarlo

`lattice3d.hlsl` (compila con dxc SM 6.0 y fxc SM 5.0; probado solo compilando, no ejecutado en GPU):

```hlsl
#include "lattice3d.hlsl"
uint3 shift = Pcg3d(uint3(pixel.xy, seed));        // desplazamiento aleatorio por píxel (32 bits por eje)
for (uint k = 0; k < 64; ++k) {
    float3 u = Lattice3DSample(k, 6u, shift);       // n = 2^6 = 64 muestras
    // u.x -> distancia a lo largo del rayo, u.yz -> punto en la luz de área ...
}
```

* Solo enteros hasta el final: `((k*g) << (32-log2n)) + shift` es exactamente k·g/n + desplazamiento
  módulo 1 en coma fija 0.32; luego 24 bits → float. Error < 2^-24 (comprobado contra fracciones exactas).
* `n` = 4 … 1024, potencia de dos. Por defecto (`LATTICE3D_ODD 1`) usa el mejor g con todas las
  coordenadas impares: cada eje queda estratificado en n valores distintos. Con `LATTICE3D_ODD 0` usa
  el óptimo absoluto (alguna coordenada par en ciertos n). Para n = 1024 coinciden: g = (1, 17, 111).
* `Lattice3DSampleProgressive(i, …)`: si acumulas una muestra por frame, recorre k en orden de bits
  invertidos; cada prefijo de 2^j muestras es a su vez un retículo.
* `Lattice3DTent(u)`: transformación "tienda" opcional; mejora la función suave con n ≥ 256 y la niebla
  siempre, pero empeora la función suave y el motion blur con n ≤ 64 (ver tablas).
* Otro n (no potencia de dos): `Lattice3DSampleN(k, n, g, shift)` con g de `results/search_2_1024.txt`.
* Más de 3 dimensiones: usa un retículo 3D por bloque (rebote, luz…) con un `seed` distinto en cada uno.
* Es un conjunto de tamaño fijo: no es progresivo como Sobol salvo en potencias de dos (orden de bits invertidos).

## Errores medidos (medición, no demostración)

RMSE relativo por píxel, 64 configuraciones de píxel × 48 aleatorizaciones, semilla 1
(`results/bench_seed1.txt`; con la semilla 2, `results/bench_seed2.txt`, los cocientes cambian como mucho 0.19, salvo el retículo con g al azar). Entre paréntesis:
cociente frente a Sobol con scrambling de Owen (< 1 = mejor que Sobol). Intervalos bootstrap del 90 %
en `results/`. "retículo" = el g por defecto del HLSL.

**Niebla homogénea con borde de sombra** (distancia en el rayo + punto en la luz de área):

| n | ruido blanco | R3 | Halton (scr.) | Sobol (Owen) | retículo | retículo + tienda | retículo g al azar |
|---|---|---|---|---|---|---|---|
| 16 | 3.6e-1 (2.3) | 2.3e-1 (1.5) | 2.0e-1 (1.3) | 1.6e-1 | 2.1e-1 (1.33) | 1.6e-1 (1.04) | 3.0e-1 (1.9) |
| 64 | 1.9e-1 (3.1) | 7.2e-2 (1.2) | 7.1e-2 (1.2) | 6.0e-2 | 9.4e-2 (1.57) | 5.4e-2 (0.90) | 1.4e-1 (2.4) |
| 256 | 8.8e-2 (3.7) | 2.8e-2 (1.2) | 2.6e-2 (1.1) | 2.4e-2 | 2.3e-2 (0.95) | 2.3e-2 (0.95) | 7.2e-2 (3.0) |
| 1024 | 4.5e-2 (4.7) | 1.3e-2 (1.4) | 1.1e-2 (1.1) | 9.5e-3 | 2.3e-2 (2.44) | 9.0e-3 (0.94) | 4.7e-2 (5.0) |

**Luz de área con motion blur** (punto en la luz + tiempo; el oclusor se mueve):

| n | ruido blanco | R3 | Halton (scr.) | Sobol (Owen) | retículo | retículo + tienda | retículo g al azar |
|---|---|---|---|---|---|---|---|
| 16 | 1.6e-1 (1.3) | 8.1e-2 (0.65) | 1.2e-1 (0.94) | 1.3e-1 | 7.7e-2 (0.62) | 2.0e-1 (1.57) | 9.5e-2 (0.76) |
| 64 | 7.8e-2 (1.8) | 4.1e-2 (0.95) | 4.6e-2 (1.07) | 4.3e-2 | 2.8e-2 (0.65) | 4.0e-2 (0.92) | 4.7e-2 (1.08) |
| 256 | 4.0e-2 (2.3) | 2.0e-2 (1.17) | 1.8e-2 (1.05) | 1.7e-2 | 1.0e-2 (0.59) | 1.4e-2 (0.83) | 2.3e-2 (1.32) |
| 1024 | 2.0e-2 (3.1) | 1.2e-2 (1.91) | 7.1e-3 (1.10) | 6.4e-3 | 5.3e-3 (0.82) | 5.5e-3 (0.85) | 1.2e-2 (1.78) |

**Función 3D suave, no periódica:**

| n | ruido blanco | R3 | Halton (scr.) | Sobol (Owen) | retículo | retículo + tienda | retículo g al azar |
|---|---|---|---|---|---|---|---|
| 16 | 1.5e-1 (1.2) | 4.7e-2 (0.40) | 1.1e-1 (0.92) | 1.2e-1 | 6.4e-2 (0.54) | 1.1e-1 (0.95) | 5.9e-2 (0.50) |
| 64 | 7.4e-2 (1.8) | 2.2e-2 (0.54) | 3.9e-2 (0.96) | 4.1e-2 | 6.2e-3 (0.15) | 5.5e-2 (1.36) | 2.9e-2 (0.70) |
| 256 | 3.7e-2 (3.9) | 6.4e-3 (0.66) | 1.3e-2 (1.36) | 9.7e-3 | 2.0e-3 (0.21) | 2.7e-3 (0.28) | 1.5e-2 (1.53) |
| 1024 | 1.8e-2 (9.4) | 1.3e-3 (0.67) | 3.2e-3 (1.64) | 1.9e-3 | 9.9e-4 (0.51) | 7.2e-4 (0.37) | 6.4e-3 (3.29) |

Detalles: Sobol con scrambling de Owen por hash (Burley 2020), Halton con permutaciones aleatorias
(scipy), R3 = secuencia aditiva con φ3 = 1.22074… y desplazamiento aleatorio, retículos con
desplazamiento aleatorio de 32 bits emulando el HLSL bit a bit. Referencia por píxel con 4×2^20 puntos
Sobol‑Owen (error relativo estimado 5e‑5, 3e‑5 y 1e‑7). Código: `bench/bench3d.py`.

## Cuándo merece la pena y cuándo no

* **Sí**: 3 dimensiones acopladas y sin bordes alineados con los ejes de muestreo — luz de área + tiempo
  (motion blur), funciones suaves (fase, atenuación, texturas volumétricas). Medido: 18–41 % menos error
  que Sobol‑Owen en motion blur y entre 1.9 y 6.7 veces menos en la función suave, con la misma cantidad de muestras.
* **No**: niebla con borde de sombra (discontinuidad en la distancia del rayo). Sin la transformación
  tienda el retículo es hasta 2.4× peor que Sobol‑Owen; con ella queda empatado (0.90–1.04). Ahí usa Sobol.
* **No** si necesitas un número de muestras arbitrario o progresivo fino (1, 2, 3… muestras): Sobol‑Owen
  es progresivo y no pierde calidad en prefijos arbitrarios.
* **No** uses un g cualquiera: en estas pruebas, un g al azar da entre 0.9 y 7.5 veces el error del g de la tabla, y sale peor en
  11 de los 12 casos. Lo que paga es la búsqueda.
* La tienda: úsala en la niebla siempre y en lo suave con n ≥ 256; con n ≤ 64 en lo suave o en motion blur empeora.
* Son tres integrandos sintéticos; en una escena real comprueba con tu propio integrando.

## Lo matemático (resumen; detalles en `PROOF.md`)

* **Tabla exacta** D3(n) para todo n ≤ 1024 (`results/search_2_1024.txt`), certificada por dos algoritmos
  distintos (el certificador tarda entre 1,5 y 6 minutos según la carga de la máquina) y por fuerza bruta sin simetrías para n ≤ 48.
* **Teorema 1 (demostrado)**: D3(n)^3 < 2n^4 para todo n (la cota de Hermite nunca se alcanza: un retículo
  rank‑1 no puede ser exactamente FCC).
* **Teorema 2 (demostrado)**: para n = 4s^3+3s y g = (1, 2s²+s+1, 2s²−s+1) la distancia mínima al cuadrado
  es exactamente 2sn; por tanto el 2 del Teorema 1 es óptimo. Que sea el mejor posible está certificado
  para s ≤ 16 (n ≤ 16432) y es conjetura para s mayor.
