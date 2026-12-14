//! Verify a strict Jensen gap using one order-eight hit per base.
//! Usage: witness B base.txt primes.txt (the latter decompressed).
use std::{env, fs};

const SCALE: u128 = 1_000_000_000_000_000;
const LIMIT: usize = 1_000_000;

fn order(b: usize, q: usize) -> usize {
    let mut x = 1;
    for d in 1..q {
        x = x * b % q;
        if x == 1 {
            return d;
        }
    }
    panic!("not invertible")
}

// Fixed point enclosure of 2 atanh((b-1)/(b+1)), keeping 100 terms.
// Bound the remaining geometric series starting with x^201.
fn log_bounds(b: u128) -> (u128, u128) {
    let (a, c) = (b - 1, b + 1);
    let (mut l, mut h) = (SCALE * a / c, (SCALE * a).div_ceil(c));
    let (mut lo, mut hi) = (0, 0);
    for j in 0..100 {
        lo += 2 * l / (2 * j + 1);
        hi += (2 * h).div_ceil(2 * j + 1);
        l = l * a * a / (c * c);
        h = (h * a * a).div_ceil(c * c);
    }
    hi += (2 * h * c * c).div_ceil(201 * (c * c - a * a));
    (lo, hi)
}

fn main() {
    let args: Vec<_> = env::args().collect();
    let b: usize = args[1].parse().unwrap();
    let (q, period, class, count, hits): (_, _, _, _, &[(usize, usize)]) = match b {
        3 => (
            41,
            36,
            2,
            2,
            &[
                (13, 0),
                (5, 0),
                (7, 1),
                (757, 8),
                (73, 10),
                (19, 11),
                (37, 5),
            ],
        ),
        5 => (313, 12, 1, 1, &[(3, 0), (31, 1), (13, 3), (7, 3)]),
        6 => (1297, 12, 1, 1, &[(7, 0), (43, 2), (37, 3), (31, 3)]),
        7 => (
            1201,
            36,
            1,
            4,
            &[
                (19, 0),
                (5, 3),
                (43, 4),
                (37, 8),
                (1063, 7),
                (13, 2),
                (181, 8),
            ],
        ),
        10 => (73, 12, 1, 2, &[(11, 0), (37, 2), (101, 3)]),
        _ => panic!("no witness"),
    };
    let base: Vec<usize> = fs::read_to_string(&args[2])
        .unwrap()
        .trim()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    let added: Vec<usize> = fs::read_to_string(&args[3])
        .unwrap()
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    let mut present = vec![false; LIMIT];
    for &p in base.iter().chain(&added) {
        assert!(p >= 2 && !present[p]);
        present[p] = true;
    }
    let mut prime = vec![true; LIMIT];
    let (mut lo, mut hi) = log_bounds(b as u128);
    for p in 2..LIMIT {
        assert_eq!(present[p], prime[p] && b * (b - 1) % p != 0);
        if prime[p] {
            for i in (2 * p..LIMIT).step_by(p) {
                prime[i] = false;
            }
            let p = p as u128;
            lo = lo * (p - 1) / p;
            hi = (hi * (p - 1)).div_ceil(p);
        }
    }
    assert!(added.contains(&q));
    assert_eq!(order(b, q), 8);
    let mut live = vec![true; period];
    for (i, &(p, h)) in hits.iter().enumerate() {
        assert!(base.contains(&p) && hits[..i].iter().all(|&(other, _)| other != p));
        let d = order(b, p);
        assert!(h < d && period % d == 0);
        for j in (h..period).step_by(d) {
            live[j] = false;
        }
    }
    let survivors: Vec<usize> = (0..period).filter(|&j| live[j]).collect();
    assert_eq!(survivors.len(), count);
    assert!(survivors.iter().all(|&j| j % 4 == class));
    let n = count as u128 * SCALE;
    let t = period as u128;
    assert!(n < 2 * t * lo && lo <= hi && hi * t < n);
    // Emit the two witness table entries directly for check.py.
    let pairs = hits
        .iter()
        .map(|(p, h)| format!("({p},{h})"))
        .collect::<Vec<_>>()
        .join(",");
    let live_text = survivors
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    println!(r"{b}&{q}&\({pairs}\)&{period}&\({live_text}\)\\");
    let unit = SCALE / 100_000_000;
    assert!(lo % unit != 0 && hi % unit != 0);
    assert_eq!(period % survivors.len(), 0);
    let den = period / survivors.len();
    println!(
        r"{b}&\(1/{}\)&\((0.{:08},0.{:08})\)&\(1/{den}\)\\",
        2 * den,
        lo / unit,
        hi.div_ceil(unit)
    );
}

#[cfg(test)]
mod tests {
    fn gcd(mut a: usize, mut b: usize) -> usize {
        while b != 0 {
            (a, b) = (b, a % b);
        }
        a
    }
    fn lcm(a: usize, b: usize) -> usize {
        a / gcd(a, b) * b
    }

    // Base period a, two unit periods d and e. Compare the integer sum
    // over every shift fiber with the closed form times its denominator.
    #[test]
    fn exact_fibers_and_caps() {
        for (a, d, e) in [(1, 3, 3), (2, 3, 6), (4, 4, 2), (3, 2, 4), (3, 4, 5)] {
            let t = lcm(a, lcm(d, e));
            let star = lcm(gcd(a, d), lcm(gcd(a, e), gcd(d, e)));
            for bits in 0usize..(1 << (a + d + e)) {
                let live = |r: usize| (bits >> (r % a)) & 1;
                let u = |x: usize| 1 - ((bits >> (a + x % d)) & 1);
                let v = |x: usize| 1 - ((bits >> (a + d + x % e)) & 1);
                let mut counts = vec![0; d * e];
                for i in 0..d {
                    for j in 0..e {
                        counts[i * e + j] =
                            (0..t).map(|r| live(r) * u(r + d - i) * v(r + e - j)).sum();
                    }
                }
                for m in (1..=t).filter(|m| t % m == 0) {
                    let (g, h) = (gcd(m, d), gcd(m, e));
                    let lifts = d / g * (e / h);
                    let mut profile = vec![0; m];
                    for r in 0..t {
                        profile[r % m] += live(r);
                    }
                    let cap = t.div_ceil(3);
                    let mut payoff = 0;
                    for i in 0..g {
                        for j in 0..h {
                            let numerator: usize = (0..m)
                                .map(|s| {
                                    let f: usize = (i..d).step_by(g).map(|x| u(s + d - x)).sum();
                                    let k: usize = (j..e).step_by(h).map(|x| v(s + e - x)).sum();
                                    profile[s] * f * k
                                })
                                .sum();
                            let mut total = 0;
                            for x in (i..d).step_by(g) {
                                for y in (j..e).step_by(h) {
                                    total += counts[x * e + y];
                                    if m % star == 0 {
                                        assert_eq!(counts[x * e + y] * lifts, numerator);
                                    }
                                }
                            }
                            assert_eq!(total, numerator);
                            payoff += numerator.min(cap * lifts);
                        }
                    }
                    let exact: usize = counts.iter().map(|&n| n.min(cap)).sum();
                    let scalar = counts.iter().sum::<usize>().min(cap * d * e);
                    assert!(exact <= payoff && payoff <= scalar);
                    if m % star == 0 {
                        assert_eq!(exact, payoff);
                    }
                }
            }
        }
    }

    // A factor shared with the fixed base can be indispensable.
    #[test]
    fn shared_odd_factor() {
        // b=2, base prime 7 of order 3, sole unit prime 73 of order 9.
        assert_eq!((super::order(2, 7), super::order(2, 73)), (3, 9));
        let count = |t| (0..9).filter(|&r| r % 3 != 0 && r != t).count();
        assert_eq!((count(0), count(1), count(3)), (6, 5, 6));
    }
}
