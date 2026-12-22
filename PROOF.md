# Maximal minimum distance of 3D rank-1 lattices: proofs and certificates

## Setting

For n ≥ 2 and g = (g1,g2,g3) ∈ Z_n^3 let L(g) = {k·g/n mod 1 : k = 0..n−1} on the torus [0,1)^3.
With c(x) = min(x mod n, n − (x mod n)) put

  d2(g) = min_{1≤k≤n−1} Σ_i c(k·g_i)^2  (squared minimum torus distance, in units 1/n^2, an integer),
  D3(n) = max_g d2(g).

Notation: Λ'(g) = nZ^3 + Z·g ⊂ Z^3 (integer lattice), M(g) = {h ∈ Z^3 : h·g ≡ 0 (mod n)},
ord(g) = order of g in the group Z_n^3. λ1(L)^2 is the squared length of a shortest nonzero vector of a lattice L.

Status labels used below: **proved** (complete argument in this file), **certified** (exact integer
computation by two independent programs), **conjecture** (supported by certified computation only).

---

## 1. Which generators the searches cover (proved)

**Lemma 1 (units).** If u is a unit mod n then d2(u·g) = d2(g).
*Proof.* k ↦ uk permutes {1,…,n−1} mod n, so {k·ug mod n} and {k·g mod n} are the same multiset. ∎

**Lemma 2 (normalising g1).** For every a ∈ Z_n there is a unit u with u·a ≡ e (mod n), where
e = gcd(a, n) (with gcd(0,n) = n, i.e. e ≡ 0).
*Proof.* If a ≡ 0 take u = 1. Otherwise write a = e·a' with gcd(a', n/e) = 1 and pick v with
v·a' ≡ 1 (mod n/e), gcd(v, n/e) = 1. Let t be the product of the primes p | n with p ∤ v (t = 1 if
there are none) and u = v + (n/e)·t. For a prime p | n: if p | v then p ∤ n/e and p ∤ t, so
u ≡ (n/e)·t ≢ 0 (mod p); if p ∤ v then p | t and u ≡ v ≢ 0 (mod p). So u is a unit mod n, and
u ≡ v (mod n/e) gives u·a = e·(u·a') ≡ e (mod n). ∎
(This covers generators with no coordinate coprime to n: then e > 1 and g1 is normalised to the divisor e.)

**Lemma 3 (isometries).** Replacing one coordinate g_i by n − g_i, or permuting coordinates, does not
change d2, because c(−x) = c(x) and the sum is symmetric.

**Lemma 4 (degenerate g).** ord(g) = n ⇔ gcd(g1,g2,g3,n) = 1. If ord(g) < n then some k ∈ [1,n−1]
has k·g ≡ 0 and d2(g) = 0; since d2(1,0,0) = 1, such g are never maximisers.

**Proposition 1 (search domain).** Every g is equivalent (same d2) to a g' in

  Dom(n) = { (e, g2, g3) : e | n (e = n read as 0), 0 ≤ g2 ≤ g3 ≤ ⌊n/2⌋, gcd(e,g2,g3,n) = 1 }

or has d2(g) = 0. Hence D3(n) = max over Dom(n) of d2.
*Proof.* Lemma 2 applied to a = g1 gives a unit u with u·g = (e, ·, ·); Lemma 1 keeps d2. Lemma 3
moves g2, g3 into [0, n/2] (x ↦ n − x) and orders them, without touching the first coordinate.
Lemma 4 removes the rest. ∎

**Lemma 5 (lattice form).** If ord(g) = n then d2(g) = λ1(Λ'(g))^2.
*Proof.* A vector of Λ' is k·g + n·z. For k ≢ 0 (mod n) the shortest such vector over z ∈ Z^3 has
length^2 Σ c(k g_i)^2, so the minimum over these is d2(g) ≤ 3(n/2)^2 = 3n^2/4. For k ≡ 0 the nonzero
vectors lie in nZ^3 and have length^2 ≥ n^2 > 3n^2/4. ∎

Λ' has index n^2 in Z^3 (covolume n^2) because Λ'/nZ^3 is cyclic of order n. Its dual is described by
M(g): with Λ = Λ'/n = Z^3 + Z g/n one has Λ* = M(g), a **sublattice of Z^3 of index n with cyclic
quotient** Z^3/M ≅ Z_n (the map h ↦ h·g mod n is onto when gcd(g,n) = 1). So

  D3(n) = n^2 · max { λ1(M*)^2 : M ⊂ Z^3, [Z^3 : M] = n, Z^3/M cyclic }.

---

## 2. Theorem 1 — the Hermite bound, never attained (proved)

**Theorem 1.** For every n ≥ 2, D3(n)^3 < 2·n^4. Equivalently D3(n) ≤ the largest integer d with d^3 < 2n^4.

*Proof.* By Lemma 5, D3(n) = λ1(Λ')^2 for a 3-dimensional lattice of covolume n^2. Hermite's constant
in dimension 3 is γ3 = 2^{1/3} (Gauss 1831), i.e. λ1^2 ≤ 2^{1/3}·covol^{2/3}, which gives
D3(n)^3 ≤ 2n^4; and equality holds only for lattices similar to the face-centred cubic lattice
(FCC = A3 = D3 is the unique critical lattice in dimension 3; see e.g. Conway–Sloane, *Sphere Packings,
Lattices and Groups*, ch. 1 and 6, or Martinet, *Perfect Lattices in Euclidean Spaces*, ch. 2).
It remains to show that Λ' is never similar to FCC.

Suppose it is. Then Λ = Λ'/n is similar to FCC, so its dual M = Λ* is similar to FCC*, which is
similar to BCC. Take a basis of M that is the image of the basis (1,1,1), (1,1,−1), (1,−1,1) of
BCC0 = {x ∈ Z^3 : x1 ≡ x2 ≡ x3 (mod 2)}; its Gram matrix is μ·G, with

  G = [[3,1,1],[1,3,−1],[1,−1,3]],  det G = 16,  Smith normal form of G = diag(1,4,4).

(a) μ is a perfect square and n = 4r^3. M ⊂ Z^3 is integral, so the off-diagonal entries ±μ are
integers: μ ∈ Z. The Gram determinant equals [Z^3:M]^2: 16μ^3 = n^2, so μ^3 = (n/4)^2 is an integer
that is the square of a rational, hence a perfect square, hence μ = r^2 and n = 4r^3.

(b) r = 1. The discriminant group M#/M (M# the dual of M) is Z^3/(μG)Z^3 ≅ Z_{r^2} × Z_{4r^2} × Z_{4r^2},
of exponent 4r^2. Since M is integral, Z^3 ⊂ M#, so Z^3/M ≅ Z_n = Z_{4r^3} is a subgroup of M#/M and
contains an element of order 4r^3. Thus 4r^3 | 4r^2, so r = 1 and n = 4.

(c) n = 4 is impossible. Then M has a basis of three vectors of norm 3. The only vectors of norm 3 in
Z^3 are (±1,±1,±1), all in BCC0; so M ⊆ BCC0, and both have index 4 in Z^3, so M = BCC0. But
Z^3/BCC0 ≅ Z_2 × Z_2 is not cyclic. Contradiction. ∎

Second route (certified): d^3 < 2n^4 holds for every entry of the certified table (n ≤ 1024), and
D3(4) = 6 < 8 (brute force over all 64 generators). The Smith forms, the BCC Gram matrix and the
norm-3 vectors are re-derived by `theory/snf_check.py` (sympy, exact).

The bound is attained in the integer sense at n = 2 (D3(2) = 3, the BCC lattice: g = (1,1,1)).

---

## 3. Theorem 2 — an explicit family that reaches the constant 2 (proved)

**Theorem 2.** Let s ≥ 1, n = 4s^3 + 3s, a = 2s^2 + s + 1, b = 2s^2 − s + 1 and g = (1, a, b). Then

  d2(g) = 2s·n = 8s^4 + 6s^2,

with exactly 6 shortest vectors. Consequently

  D3(n)^3 / n^4 ≥ 8s^3/n = 2 / (1 + 3/(4s^2)),

and together with Theorem 1, **limsup_{n→∞} D3(n)^3/n^4 = 2**: the constant in Theorem 1 cannot be improved.

*Proof.* Identities (all checked symbolically by `theory/family_proof.py`):

  a·b − 1 = s·n,  a^2 − b = (s+1)·n,  1 + a + b = n/s = 4s^2 + 3.

So a·b ≡ 1 and a^2 ≡ b (mod n), i.e. g = (1, a, a^2) is a Korobov generator with a^3 ≡ 1 (mod n).
Since g1 = 1, ord(g) = n and Lemma 5 applies. Put

  u1 = s·(2, 2s−1, −(2s+1)) = 2s·g − n·(0,1,1) ∈ Λ',
  u2 = s·(2s−1, −(2s+1), 2) = σ(u1),  σ(x,y,z) = (y,z,x).

Λ' is σ-invariant: σ(g) = (a, b, 1) ≡ a·(1, a, b) = a·g (mod n) by a^2 ≡ b and a·b ≡ 1, and
σ(nZ^3) = nZ^3; so u2 ∈ Λ'. The determinant of the rows u1, u2, g is −s^2(4s^2+3)^2 = −n^2, the
covolume of Λ', hence (u1, u2, g) is a basis of Λ'. Its Gram matrix is, with c = s·n = 4s^4 + 3s^2,

  [[2c, −c, 0], [−c, 2c, −c], [0, −c, 2c + n/s]],

so for x ∈ Z^3

  |x1 u1 + x2 u2 + x3 g|^2 = 2c·E(x) + (n/s)·x3^2,  E(x) = x1^2 + x2^2 + x3^2 − x1x2 − x2x3.

Now 2E(x) = (x1−x2)^2 + (x2−x3)^2 + x1^2 + x3^2 is a sum of integer squares whose parity equals
(x1−x2)+(x2−x3)+x1+x3 = 2x1, i.e. it is even; it vanishes only at x = 0. So E(x) ≥ 1 for x ≠ 0 and
every nonzero vector has length^2 ≥ 2c = 2sn, with equality iff x3 = 0 and E = 1, i.e.
x = ±(1,0,0), ±(0,1,0), ±(1,1,0): six vectors (u1, u2, u1+u2 and negatives). ∎

Geometry: the six shortest vectors form a hexagonal (A2) layer in the plane x+y+z = 0, and the layers
are stacked slightly higher than in FCC (the term (n/s)·x3^2); the shape tends to FCC as s → ∞, with
relative distance deficit ≈ 1/(4s^2) in d2 (1/(8s^2) in distance).

Members with n ≤ 1024: n = 7, 38, 117, 268, 515, 882 with g = (1,4,2), (1,11,7), (1,22,16), (1,37,29),
(1,56,46), (1,79,67) and d2 = 14, 152, 702, 2144, 5150, 10584.

**Equality on the family (certified for 1 ≤ s ≤ 16; conjecture for all s).** For every s ≤ 16
(n up to 16 432) the exhaustive certificate gives D3(4s^3+3s) = 2s(4s^3+3s) exactly, i.e. this
explicit generator is optimal (`results/family_certify.txt`; s ≤ 10 also by the search program,
`results/family_search.txt`). Theorem 1 alone only gives D3(n) < 2sn + n/(2s) + O(1), so the
equality for all s is open: proving it needs an integrality argument finer than Hermite's bound.

---

## 4. The table D3(n), 2 ≤ n ≤ 1024 (certified)

`results/search_2_1024.txt`, one line per n: `n  D3(n)  #maximisers-in-Dom(n)  e g2 g3`
(lexicographically first maximiser in Dom(n)). Every listed generator has g1 = e | n; to get a
generator with g1 = 1 when e = 1 just use it as is.

Three independent routes, all exact integer arithmetic:

1. **Search** (`exact/src/bin/search.rs`): scans Dom(n) (Proposition 1); for each g computes
   min_k Σ c(k g_i)^2 with k = 1..n−1, aborting as soon as the running minimum is below the best value
   found so far. The abort never discards a maximiser (its running minimum never drops below the final
   maximum, which is ≥ every intermediate best), so D3(n) and the full list of maximisers are exact.
   Run time for n = 2..1024: 3 min 22 s, 6 threads.
2. **Certificate** (`exact/src/bin/certify.rs`, a different algorithm): for every g ∈ Dom(n) builds the
   Hermite normal form of Λ' = nZ^3 + Zg, LLL-reduces it and finds λ1^2 exactly by Fincke–Pohst
   enumeration (all norms in i64; floating point only steers the enumeration and its bounds are
   inflated by a margin, while every candidate norm is recomputed exactly). By Lemma 5 this equals
   d2(g). It recomputes max and number of maximisers for every n and compares with the search output:
   `results/certify_2_1024.txt` ends with **ALL OK** (1023 values, value and count).
   Run time for n = 2..1024: 1 min 32 s with 6 threads on a free machine, about 6 min on a busy one. This certifies the upper bounds
   D3(n) ≤ value for every n ≤ 1024 (given Proposition 1) and the lower bounds (the listed g).
3. **Brute force with no symmetry reduction** (`exact/brute_small.py`): all n^3 generators, straight
   from the definition, n ≤ 48: `results/brute_2_48.txt` **ALL OK**. This tests Proposition 1
   independently of its proof.

Further cross-check: `exact/lemma3_check.py` compares d2 from the definition with the certificate's
λ1^2 on 3000 random (n, g) with g outside Dom(n) (0 mismatches).

Restricted variant (one route only, labelled as such): best d2 among g with every coordinate coprime
to n, for n = 2^m (`results/search_pow2_coprime.txt`, search program with option `coprime`). These are
the generators used by default in `lattice3d.hlsl` (each axis stratified).

### Reproduce

```
cd exact
set CARGO_TARGET_DIR=<short path>      (long Windows paths break the MSVC linker)
cargo build --release
search  2 1024 6           > ../results/search_2_1024.txt
certify 2 1024 ../results/search_2_1024.txt > ../results/certify_2_1024.txt
python brute_small.py 48 ../results/search_2_1024.txt
python lemma3_check.py <path to certify.exe>
python ../theory/family_proof.py ; python ../theory/snf_check.py
```

## 5. Literature checked (novelty)

* Dammertz & Keller, *Image Synthesis by Rank-1 Lattices* (MCQMC 2006):
  maximised-minimum-distance (MMD) lattices in **2D only** (Korobov form; Table 1 there is about
  (0,2,2)-nets). They note that restricting to gcd(n, g_i) = 1 or to Korobov form can miss the MMD optimum.
* Dammertz, Dammertz & Keller, *Efficient Search for Two-Dimensional Rank-1 Lattices* (MCQMC 2008): 2D only, approximate search.
* Dammertz, Keller & Dammertz, *Simulation on Rank-1 Lattices*: complete 2D MMD table for n = 2^i; in 3D
  only one example lattice is used (n = 32768, Korobov a = 10871), no 3D table, no optimality claim.
* US 7,589,729 B2 (*Image synthesis by rank-1 lattices*) and US 8,259,106 B2: tables of 2D Korobov MMD
  lattices (shown as figures); s > 2 only mentioned as future work.
* Lyu, Yuan & Lin, arXiv:2011.06446 (NeurIPS 2020): closed-form subgroup lattices for d = 50..500 versus
  Korobov search; no 3D table.
* Liu, Han & Jiang, *Rank-1 Lattices for Efficient Path Integral Estimation* (CGF 40(2), 2021): rank-1
  lattices for path integrals versus Sobol'; the PDF could not be read here, so whether it contains 3D
  MMD tables is **not verified**.
* Sakai & Goda, arXiv:2602.15390 (2026): Korobov parameters for d = 3 at selected primes, chosen by the
  product λ1(Λ)·λ1(Λ⊥) (mesh-ratio proxy), not by the exact maximin distance; states that no explicit
  construction of good generating vectors is known for d ≥ 3.

Conclusion: no published table of the exact D3(n) over **all** generators (general, not Korobov) was
found, for any range of n; the closest are the Korobov-restricted 3D parameters of Sakai & Goda at a few
primes under a different criterion. Theorem 1 is a direct consequence of classical facts (Gauss'
bound and the discriminant group); the family of Theorem 2 (Korobov, a^3 ≡ 1 mod 4s^3+3s) was not found
in the sources above. Absence from these sources is not proof of novelty.

## 6. What is not proved

* Equality D3(4s^3+3s) = 2s(4s^3+3s) for s > 16.
* Any closed formula for D3(n) in general; D3 is not monotone (e.g. D3(22) = 68 > D3(23) = 65).
* Theorem 1 relies on the classical facts γ3^3 = 2 and uniqueness of the critical lattice in
  dimension 3, cited, not re-proved here.
