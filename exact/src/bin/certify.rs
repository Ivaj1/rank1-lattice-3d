// Independent certificate for D3(n): a different algorithm from search.rs.
// For EVERY g in the reduced domain (g1=e|n, 0<=g2<=g3<=n/2, gcd(e,g2,g3,n)=1) it builds the integer
// lattice L' = nZ^3 + Zg (Hermite normal form), LLL-reduces it and finds its exact shortest vector by
// Fincke-Pohst enumeration (exact i64 norms; floats only steer the enumeration, with a safety margin).
// By PROOF.md Lemma 3, d2(g) = lambda_1(L')^2. Prints n, max, #maximisers, first maximiser, and compares
// with a table file if given.  Usage: certify NMIN NMAX [table.txt]
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
type V = [i64; 3];
fn gcd(a: i64, b: i64) -> i64 { if b == 0 { a.abs() } else { gcd(b, a % b) } }
fn dot(a: &V, b: &V) -> i64 { a[0] * b[0] + a[1] * b[1] + a[2] * b[2] }
fn hnf(mut rows: Vec<V>) -> [V; 3] {
    let mut out: Vec<V> = vec![];
    for c in 0..3 {
        loop {
            let nz: Vec<usize> = (0..rows.len()).filter(|&i| rows[i][c] != 0).collect();
            if nz.len() <= 1 { if nz.len() == 1 { out.push(rows.remove(nz[0])); } break; }
            let p = *nz.iter().min_by_key(|&&i| rows[i][c].abs()).unwrap();
            let pr = rows[p];
            for &i in &nz { if i != p { let q = rows[i][c] / pr[c]; for j in 0..3 { rows[i][j] -= q * pr[j]; } } }
        }
    }
    assert_eq!(out.len(), 3);
    [out[0], out[1], out[2]]
}
fn shortest(mut b: [V; 3]) -> i64 {
    // LLL, delta = 0.99, size reduction with exact integer updates
    let mut k = 1usize;
    loop {
        // Gram-Schmidt in f64
        let gs = |b: &[V; 3]| {
            let mut bs = [[0f64; 3]; 3]; let mut mu = [[0f64; 3]; 3]; let mut bb = [0f64; 3];
            for i in 0..3 {
                let mut v = [b[i][0] as f64, b[i][1] as f64, b[i][2] as f64];
                for j in 0..i {
                    mu[i][j] = (b[i][0] as f64 * bs[j][0] + b[i][1] as f64 * bs[j][1] + b[i][2] as f64 * bs[j][2]) / bb[j];
                    for t in 0..3 { v[t] -= mu[i][j] * bs[j][t]; }
                }
                bs[i] = v; bb[i] = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
            }
            (mu, bb)
        };
        if k >= 3 { break; }
        for j in (0..k).rev() {
            let (mu, _) = gs(&b);
            let q = mu[k][j].round() as i64;
            if q != 0 { for t in 0..3 { b[k][t] -= q * b[j][t]; } }
        }
        let (mu, bb) = gs(&b);
        if bb[k] >= (0.99 - mu[k][k - 1] * mu[k][k - 1]) * bb[k - 1] { k += 1; } else { b.swap(k, k - 1); k = if k > 1 { k - 1 } else { 1 }; }
    }
    // Gram-Schmidt of the reduced basis
    let mut bs = [[0f64; 3]; 3]; let mut mu = [[0f64; 3]; 3]; let mut bb = [0f64; 3];
    for i in 0..3 {
        let mut v = [b[i][0] as f64, b[i][1] as f64, b[i][2] as f64];
        for j in 0..i {
            mu[i][j] = (b[i][0] as f64 * bs[j][0] + b[i][1] as f64 * bs[j][1] + b[i][2] as f64 * bs[j][2]) / bb[j];
            for t in 0..3 { v[t] -= mu[i][j] * bs[j][t]; }
        }
        bs[i] = v; bb[i] = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    }
    let mut best = dot(&b[0], &b[0]).min(dot(&b[1], &b[1])).min(dot(&b[2], &b[2]));
    // Fincke-Pohst: all x with |sum x_i b_i|^2 < best; float bound inflated by a margin, norms checked exactly
    let r = |best: i64| best as f64 * (1.0 + 1e-9) + 1.0;
    let lim3 = (r(best) / bb[2]).sqrt().floor() as i64 + 1;
    for x3 in -lim3..=lim3 {
        let t3 = (x3 as f64).powi(2) * bb[2];
        if t3 > r(best) { continue; }
        let c2 = -(x3 as f64) * mu[2][1];
        let w2 = ((r(best) - t3) / bb[1]).max(0.0).sqrt() + 1e-9;
        for x2 in (c2 - w2).floor() as i64..=(c2 + w2).ceil() as i64 {
            let t2 = t3 + (x2 as f64 - c2).powi(2) * bb[1];
            if t2 > r(best) { continue; }
            let c1 = -(x3 as f64) * mu[2][0] - (x2 as f64) * mu[1][0];
            let w1 = ((r(best) - t2) / bb[0]).max(0.0).sqrt() + 1e-9;
            for x1 in (c1 - w1).floor() as i64..=(c1 + w1).ceil() as i64 {
                if x1 == 0 && x2 == 0 && x3 == 0 { continue; }
                let v = [x1 * b[0][0] + x2 * b[1][0] + x3 * b[2][0], x1 * b[0][1] + x2 * b[1][1] + x3 * b[2][1], x1 * b[0][2] + x2 * b[1][2] + x3 * b[2][2]];
                let nv = dot(&v, &v);
                if nv < best { best = nv; }
            }
        }
    }
    best
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a[1] == "one" {
        // one N G1 G2 G3 ... : print lambda_1(nZ^3+Zg)^2 for each listed (n,g) quadruple
        let w: Vec<i64> = a[2..].iter().map(|s| s.parse().unwrap()).collect();
        for c in w.chunks(4) { println!("{}", shortest(hnf(vec![[c[1] % c[0], c[2] % c[0], c[3] % c[0]], [c[0], 0, 0], [0, c[0], 0], [0, 0, c[0]]]))); }
        return;
    }
    let (n0, n1): (i64, i64) = (a[1].parse().unwrap(), a[2].parse().unwrap());
    let mut table = std::collections::HashMap::new();
    if a.len() > 3 {
        for l in std::fs::read_to_string(&a[3]).unwrap().lines() {
            let w: Vec<i64> = l.split_whitespace().map(|s| s.parse().unwrap()).collect();
            table.insert(w[0], (w[1], w[2]));
        }
    }
    let mut bad = 0;
    for n in n0..=n1 {
        let h = n / 2;
        let mut items = vec![];
        for e in (1..=n).filter(|d| n % d == 0) { for g2 in 0..=h { items.push((e % n, g2)); } }
        let items = Arc::new(items);
        let next = Arc::new(AtomicUsize::new(0));
        let res: Arc<Mutex<Vec<(i64, V)>>> = Arc::new(Mutex::new(vec![]));
        let mut hs = vec![];
        for _ in 0..6 {
            let (items, next, res) = (items.clone(), next.clone(), res.clone());
            hs.push(std::thread::spawn(move || {
                let mut bm = -1i64; let mut loc: Vec<V> = vec![];
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= items.len() { break; }
                    let (e, g2) = items[i];
                    for g3 in g2..=h {
                        if gcd(gcd(gcd(e, g2), g3), n) != 1 { continue; }
                        let s = shortest(hnf(vec![[e, g2, g3], [n, 0, 0], [0, n, 0], [0, 0, n]]));
                        if s > bm { bm = s; loc.clear(); }
                        if s == bm { loc.push([e, g2, g3]); }
                    }
                }
                let mut r = res.lock().unwrap();
                for g in loc { r.push((bm, g)); }
            }));
        }
        for t in hs { t.join().unwrap(); }
        let r = res.lock().unwrap();
        let m = r.iter().map(|p| p.0).max().unwrap();
        let mut opt: Vec<V> = r.iter().filter(|p| p.0 == m).map(|p| p.1).collect();
        opt.sort();
        let tag = match table.get(&n) { None => "", Some(&(d, c)) => if d == m && c == opt.len() as i64 { "OK" } else { bad += 1; "MISMATCH" } };
        println!("{} {} {} {} {} {} {}", n, m, opt.len(), opt[0][0], opt[0][1], opt[0][2], tag);
    }
    if !table.is_empty() { println!("{}", if bad == 0 { "ALL OK".to_string() } else { format!("{} MISMATCHES", bad) }); }
}
