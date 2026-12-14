//! Exact shift laws for selected units, with scalar fallback outside
//! the enumerated submeasure. Counts use one common denominator.
use super::*;
use base::{total, Profile};
use rayon::prelude::*;
use units::{down, Unit};

#[derive(Clone)]
struct Atom {
    v: [u64; 12],
    scalar: u64,
    w: u64,
}

fn choose(n: u64, k: u64) -> u64 {
    (1..=k).fold(1, |x, i| x * (n + 1 - i) / i)
}

// Given k distinct hits their set is uniform among the k-subsets of d.
// Distribute those hits into g equal bins without enumerating residues.
fn law(u: &Unit, m: u64) -> Vec<Atom> {
    let d = u.d;
    let g = d.gcd(&m);
    assert!(d <= 200 && g > 1);
    let mut atoms = vec![];
    for (k, &(_, p)) in u.tab.iter().enumerate() {
        let mut bins = vec![(vec![], k as u64, 1u64)];
        for _ in 0..g {
            let mut next = vec![];
            for (v, left, n) in bins {
                for j in 0..=left.min(d / g) {
                    let mut r = v.clone();
                    r.push(d - g * j);
                    next.push((r, left - j, n * choose(d / g, j)));
                }
            }
            bins = next;
        }
        let count = choose(d, k as u64);
        let mut sum = 0;
        for (v, left, n) in bins {
            if left > 0 {
                continue;
            }
            sum += n;
            let w = u64::try_from(p as u128 * n as u128 / count as u128).unwrap();
            atoms.push(Atom {
                v: std::array::from_fn(|s| v[s % g as usize]),
                scalar: d - k as u64,
                w,
            });
        }
        assert_eq!(sum, count);
    }
    atoms
}

fn product(units: &[&Unit], m: u64) -> (u64, Vec<Atom>) {
    let mut atoms = vec![Atom {
        v: [1; 12],
        scalar: 1,
        w: F,
    }];
    let mut den = 1;
    for u in units {
        let part = law(u, m);
        den *= u.d;
        let mut next = vec![];
        for x in &atoms {
            for y in &part {
                let w = down(x.w, y.w);
                if w != 0 {
                    next.push(Atom {
                        v: std::array::from_fn(|s| x.v[s] * y.v[s]),
                        scalar: x.scalar * y.scalar,
                        w,
                    });
                }
            }
        }
        atoms = next;
    }
    assert!(atoms.iter().map(|a| a.w).sum::<u64>() <= F);
    (den, atoms)
}

// For an integer y with effective count y/den, evaluate a supporting
// line to the deficit at the nearest integer count. Rounding its slope
// up makes it a lower bound everywhere. No interpolation across kinks.
struct Lines {
    den: u64,
    lines: Vec<(u64, u64)>,
}
impl Lines {
    fn new(tail: &Tail, t: u64, den: u64) -> Self {
        // h and the rounded prefix moment are at most F by Tail::new.
        // Bound the largest unshifted product before shifting any bits.
        assert!(u128::from(F) * u128::from(t) < (1u128 << (120 - SHIFT)));
        assert!(den > 0);
        let threshold = tail.threshold as u128;
        let lines = (0..=t)
            .map(|v| {
                let i = tail.cdf.partition_point(|&(h, _, _)| {
                    ((h as u128 * v as u128) << SHIFT) <= threshold * F as u128
                });
                let (_, a, b) = tail.cdf[i - 1];
                let slope = ((b as u128) << SHIFT).div_ceil(threshold * den as u128);
                (a, u64::try_from(slope).unwrap())
            })
            .collect();
        Self { den, lines }
    }
    fn eval(&self, y: u64) -> u64 {
        let (a, s) = self.lines[usize::try_from((y + self.den / 2) / self.den).unwrap()];
        a.saturating_sub(s.saturating_mul(y))
    }
}

fn fine(v: &Profile, atoms: &[Atom], lines: &Lines) -> u64 {
    let mut sum = 0u128;
    for a in atoms {
        let y = v.iter().zip(a.v).map(|(&x, h)| x as u64 * h).sum();
        sum += a.w as u128 * lines.eval(y) as u128;
    }
    weighted_mean(sum)
}

fn coarse(t: u64, lines: &Lines, atoms: &[Atom]) -> Vec<u64> {
    let mut scalar = BTreeMap::<u64, u64>::new();
    for a in atoms {
        *scalar.entry(a.scalar).or_default() += a.w;
    }
    (0..=t)
        .into_par_iter()
        .map(|v| {
            let s: u128 = scalar
                .iter()
                .map(|(&h, &w)| w as u128 * lines.eval(v * h) as u128)
                .sum();
            weighted_mean(s)
        })
        .collect()
}

// m=1 has no vector units. The same linear bounds and histogram
// summation are used for the scalar contribution at m=12.
pub fn control(input: &Input, tail: &Tail) -> BigUint {
    let (den, atoms) = product(&[], 1);
    input.sum(&coarse(input.t, &Lines::new(tail, input.t, den), &atoms))
}

pub fn solve(input: &Input, limit: usize, orders: &[u64], k: u32, paired: bool) {
    assert!((1..=17).contains(&k) && limit > 0);
    let (selected, other): (Vec<_>, Vec<_>) =
        input.units.iter().partition(|u| orders.contains(&u.d));
    for (i, &d) in orders.iter().enumerate() {
        assert!(!orders[..i].contains(&d), "duplicate requested order {d}");
        assert_eq!(
            selected.iter().filter(|u| u.d == d).count(),
            1,
            "expected exactly one unit of order {d}"
        );
    }
    let joined;
    let mut pairs = 0;
    let other = if paired {
        joined = units::paired(&other);
        let replaced = other.partition_point(|u| u.d <= 200);
        // Each disjoint pair replaces two units by one.
        pairs = replaced - joined.len();
        joined
            .iter()
            .chain(other[replaced..].iter().copied())
            .collect()
    } else {
        other
    };
    let (rows, tail) = rayon::join(
        || base::build(input, limit),
        || Tail::new(units::convolve(&other, k), input.threshold),
    );
    let (den, atoms) = product(&selected, 12);
    let lines = Lines::new(&tail, input.t, den);
    eprintln!(
        "K={k} tail={} vectors={} den={den}",
        tail.cdf.len() - 1,
        atoms.len()
    );
    let coarse = coarse(input.t, &lines, &atoms);
    let baseline = input.sum(&coarse);
    // The scalar estimate is valid separately for every profile with
    // this total. Replace it only where the fine estimate is better.
    let gain: u128 = rows
        .par_iter()
        .map(|&(p, v)| {
            let diff = fine(&v, &atoms, &lines).saturating_sub(coarse[total(&v)]);
            p as u128 * diff as u128
        })
        .sum();
    assert!(gain <= F_SQUARED);
    let def = &baseline + (&input.mass * gain / F);
    println!("b={} m=12 orders={orders:?} paired={paired} limit={limit} K={k} scalar_up=0.{:012} upper=0.{:012} ceil=0.{:08} pairs={pairs}",
        input.b,input.ceiling(&baseline,12),input.ceiling(&def,12),input.ceiling(&def,8));
}

#[test]
fn two_units_against_all_hit_assignments() {
    // Two same-order primes (allow collisions), then a second unit.
    let a = Unit::new(8, &[17, 41]);
    let b = Unit::new(6, &[7]);
    let (den, atoms) = product(&[&a, &b], 12);
    let v = [2, 1, 0, 0, 1, 3, 2, 0, 1, 1, 0, 1];
    let mut direct = [0u64; 13];
    for x in 0..17 {
        for y in 0..41 {
            for z in 0..7 {
                // r mod 24 runs over both lifts of each class mod 12.
                let live: u64 = (0..24)
                    .filter(|&r| r % 8 != x && r % 8 != y && r % 6 != z)
                    .map(|r| v[r % 12] as u64)
                    .sum();
                for (t, entry) in direct.iter_mut().enumerate().skip(1) {
                    *entry += (2 * t as u64).saturating_sub(live)
                }
            }
        }
    }
    for (t, &n) in direct.iter().enumerate().skip(1) {
        let lines = Lines::new(&Tail::new(vec![(F, F)], (t as u64) << SHIFT), 12, den);
        let estimate = fine(&v, &atoms, &lines);
        let exact = (n as u128 * F as u128 / (17 * 41 * 7 * 2 * t as u128)) as u64;
        assert!(estimate <= exact && exact - estimate < 10_000);
    }
}
