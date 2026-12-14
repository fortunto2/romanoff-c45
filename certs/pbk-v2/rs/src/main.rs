//! Run from the certificate directory. All upper bounds use integer arithmetic.
use flate2::read::GzDecoder;
use num_bigint::BigUint;
use num_integer::Integer;
use num_traits::ToPrimitive;
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, fs, io::Read, path::Path};
mod base;
mod profile;
mod units;
const F: u64 = 1 << 62;
const SHIFT: usize = 38;
const F_SQUARED: u128 = F as u128 * F as u128;

fn weighted_mean(sum: u128) -> u64 {
    assert!(sum <= F_SQUARED);
    u64::try_from(sum / F as u128).unwrap()
}

const REPO: &str = env!("PBK_V1");
const CACHE: &str = "cache";

fn verify(dir: &Path, name: &str, raw: &str) {
    let line = format!("{name} {:x}", Sha256::digest(raw.as_bytes()));
    assert!(
        fs::read_to_string(dir.join("SHA256SUMS"))
            .unwrap()
            .lines()
            .any(|x| x == line),
        "{line}"
    );
}

struct Tail {
    threshold: u64,
    // (h, cumulative mass, upper cumulative first moment)
    cdf: Vec<(u64, u64, u64)>,
}

impl Tail {
    fn new(mut atoms: Vec<(u64, u64)>, threshold: u64) -> Self {
        assert!(threshold > 0);
        atoms.sort_unstable();
        let (mut p, mut s) = (0, 0u128);
        let mut cdf = vec![(0, 0, 0)];
        for (h, w) in atoms {
            assert!(h <= F);
            p += w;
            assert!(p <= F);
            s += h as u128 * w as u128;
            assert!(s <= F_SQUARED);
            cdf.push((h, p, u64::try_from(s.div_ceil(F as u128)).unwrap()));
        }
        Self { threshold, cdf }
    }

    // floor of a lower bound for F E[(1-H*x/threshold)_+].
    // x and threshold both use SHIFT fractional bits. Any prefix is safe.
    fn deficit(&self, x: u64) -> u64 {
        let t = self.threshold as u128;
        let i = self
            .cdf
            .partition_point(|&(h, _, _)| h as u128 * x as u128 <= t * F as u128);
        let (_, a, b) = self.cdf[i - 1];
        u64::try_from((t * a as u128).saturating_sub(x as u128 * b as u128) / t).unwrap()
    }
}

struct Input {
    b: u64,
    t: u64,
    cap: (u64, u64),
    threshold: u64,
    base: Vec<u64>,
    spec: String,
    units: Vec<units::Unit>,
    hist: Vec<(usize, BigUint)>,
    mass: BigUint,
}

impl Input {
    fn load(b: u64) -> Self {
        assert!(matches!(b, 3 | 5 | 6 | 7 | 10));
        let dir = Path::new(REPO).join(format!("certs/pbk/upper/certs/b{b}"));
        let base: Vec<u64> = fs::read_to_string(dir.join("base.txt"))
            .unwrap()
            .trim()
            .split(',')
            .map(|s| s.parse().unwrap())
            .collect();
        let spec = fs::read_to_string(dir.join("dp_args.txt")).unwrap();
        let t = base.iter().fold(12u64, |t, &q| t.lcm(&units::order(b, q)));
        assert_eq!(t, if b == 6 { 65520 } else { 720720 });
        let mass = base.iter().map(|&q| BigUint::from(q)).product::<BigUint>();
        let (units, threshold, cap) = units::load(b, &base, t, &dir);
        let mut text = String::new();
        GzDecoder::new(fs::File::open(dir.join("seed_histogram.txt.gz")).unwrap())
            .read_to_string(&mut text)
            .unwrap();
        verify(&dir, "seed_histogram", &text);
        let hist: Vec<(usize, BigUint)> = text
            .lines()
            .map(|l| {
                let (v, n) = l.split_once(' ').unwrap();
                (v.parse().unwrap(), n.parse().unwrap())
            })
            .collect();
        assert_eq!(hist.iter().map(|x| &x.1).sum::<BigUint>(), mass);
        Self {
            b,
            t,
            base,
            cap,
            threshold,
            units,
            hist,
            mass,
            spec,
        }
    }
    fn sum(&self, def: &[u64]) -> BigUint {
        self.hist.iter().map(|(v, n)| n * def[*v]).sum()
    }
    fn ceiling(&self, def: &BigUint, digits: u32) -> u64 {
        let total = &self.mass * F;
        let n = (&total - def) * self.cap.0 * 10u64.pow(digits);
        n.div_ceil(&(total * self.cap.1)).to_u64().unwrap()
    }
    fn control(&self) {
        let b = self.b;
        let dir = Path::new(REPO).join(format!("certs/pbk/upper/certs/b{b}"));
        let raw = fs::read_to_string(format!("{CACHE}/atoms-{b}.txt")).unwrap();
        verify(&dir, "atoms", &raw);
        let atoms = raw
            .lines()
            .skip(1)
            .map(|l| {
                let (h, w) = l.split_once(' ').unwrap();
                (h.parse().unwrap(), w.parse().unwrap())
            })
            .collect();
        let tail = Tail::new(atoms, self.threshold);
        assert!(self.t <= u64::MAX >> SHIFT);
        let def: Vec<_> = (0..=self.t).map(|v| tail.deficit(v << SHIFT)).collect();
        let val = self.sum(&def);
        let target = match b {
            3 => 33321556,
            5 => 37274159,
            6 => 26225350,
            7 => 28465771,
            10 => 25691972,
            _ => unreachable!(),
        };
        assert_eq!(self.ceiling(&val, 8), target);
        assert_eq!(self.ceiling(&profile::control(self, &tail), 8), target);
        println!(
            "b={b} m=1 upper=0.{:014} ceil=0.{target} PASS",
            self.ceiling(&val, 14)
        );
    }
}

fn c45() {
    let data: serde_json::Value = serde_json::from_str(
        &fs::read_to_string(Path::new(REPO).join("certs/c45-51-profile/result.json")).unwrap(),
    )
    .unwrap();
    let r = &data["runs"]["vec_400"];
    assert_eq!(r["cells"], 1088673);
    assert_eq!(r["b"].as_f64().unwrap().to_bits(), 0);
    // Decode the published binary64 part as an exact dyadic a / 2^57.
    let bits = r["a"].as_f64().unwrap().to_bits();
    assert_eq!(bits >> 52, 1023 - 6);
    let mantissa = (1 << 52) | (bits & ((1 << 52) - 1));
    assert_eq!(mantissa % 2, 0);
    let n = (1u128 << 57) - (mantissa / 2) as u128;
    assert_eq!(n, 141020067608644857);
    assert_eq!((n * 100000000).div_ceil(1 << 58), 48926165);
    println!("b=2 m=4 C45 exact recombination {n}/2^58 ceil=0.48926165 PASS");
}

fn main() {
    rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build_global()
        .unwrap();
    let args: Vec<_> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("solve") if args.len() == 6 || (args.len() == 7 && args[6] == "paired") => {
            profile::solve(
                &Input::load(args[2].parse().unwrap()),
                args[3].parse().unwrap(),
                &args[4]
                    .split(',')
                    .map(|s| s.parse().unwrap())
                    .collect::<Vec<_>>(),
                args[5].parse().unwrap(),
                args.get(6).is_some_and(|s| s == "paired"),
            );
        }
        Some("base") if args.len() == 4 => {
            base::build(
                &Input::load(args[2].parse().unwrap()),
                args[3].parse().unwrap(),
            );
        }
        Some("controls") if args.len() == 2 => {
            c45();
            for b in [6, 3, 5, 7, 10] {
                Input::load(b).control()
            }
        }
        _ => panic!("usage: h1 controls | base B LIMIT | solve B LIMIT ORDERS K [paired]"),
    }
}
