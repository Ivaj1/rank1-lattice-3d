// Exhaustive search for D3(n) = max_g min_{1<=k<n} sum_i cmin(k g_i mod n)^2  (cmin(x)=min(x,n-x)).
// Domain (see PROOF.md, Lemma 2): g1 = e divides n, 0 <= g2 <= g3 <= n/2, gcd(e,g2,g3,n)=1.
// Method: scan k = 1..n-1, abort as soon as the running minimum drops below the best value found so far.
// Output per n: D3(n), number of optimal g in the domain, lexicographically first optimal g.
// Usage: search NMIN NMAX [THREADS<=6]
use std::sync::atomic::{AtomicU32, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
fn gcd(a: u32, b: u32) -> u32 { if b == 0 { a } else { gcd(b, a % b) } }
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (n0, n1): (u32, u32) = (a[1].parse().unwrap(), a[2].parse().unwrap());
    let th: usize = if a.len() > 3 { a[3].parse().unwrap() } else { 6 };
    assert!(th <= 6);
    // optional 4th arg "coprime": only g with every coordinate coprime to n (stratified 1D projections)
    let cop = a.len() > 4 && a[4] == "coprime";
    for n in n0..=n1 {
        let h = n / 2;
        let sq: Arc<Vec<u32>> = Arc::new((0..n).map(|x| { let m = x.min(n - x); m * m }).collect());
        let mut items = vec![];
        for e in (1..=n).filter(|d| n % d == 0 && (!cop || *d == 1)) { for g2 in 0..=h { items.push((e % n, g2)); } }
        let items = Arc::new(items);
        let best = Arc::new(AtomicU32::new(0));
        let next = Arc::new(AtomicUsize::new(0));
        let found: Arc<Mutex<Vec<(u32, [u32; 3])>>> = Arc::new(Mutex::new(vec![]));
        let mut hs = vec![];
        for _ in 0..th {
            let (sq, items, best, next, found) = (sq.clone(), items.clone(), best.clone(), next.clone(), found.clone()); let cop = cop;
            hs.push(std::thread::spawn(move || {
                let mut loc = vec![];
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= items.len() { break; }
                    let (e, g2) = items[i];
                    for g3 in g2..=h {
                        if gcd(gcd(gcd(e, g2), g3), n) != 1 { continue; }
                        if cop && (gcd(g2, n) != 1 || gcd(g3, n) != 1) { continue; }
                        let cur = best.load(Ordering::Relaxed);
                        let (mut x, mut y, mut z) = (0u32, 0u32, 0u32);
                        let mut m = u32::MAX;
                        for _k in 1..n {
                            x += e; if x >= n { x -= n; }
                            y += g2; if y >= n { y -= n; }
                            z += g3; if z >= n { z -= n; }
                            let v = sq[x as usize] + sq[y as usize] + sq[z as usize];
                            if v < m { m = v; if m < cur { break; } }
                        }
                        if m >= cur { best.fetch_max(m, Ordering::Relaxed); loc.push((m, [e, g2, g3])); }
                    }
                }
                found.lock().unwrap().extend(loc);
            }));
        }
        for t in hs { t.join().unwrap(); }
        let b = best.load(Ordering::Relaxed);
        let f = found.lock().unwrap();
        let mut opt: Vec<[u32; 3]> = f.iter().filter(|p| p.0 == b).map(|p| p.1).collect();
        opt.sort();
        println!("{} {} {} {} {} {}", n, b, opt.len(), opt[0][0], opt[0][1], opt[0][2]);
    }
}
