//! Exact base-profile measurement for the C45 (Romanoff) upper bound, profile = survivors by r mod 4.
//!
//! nu0(a) = sum_s P_s(a), P_s = sigma_s * beta_s (B side sigma law from dp_seed2's --sigma-cache, A side
//! law on Z/4 from units51.py). With exact-profile units the bound reads
//!   S = E_a E_X E_V min(1/2, kappa * X * sum_s P_s(a) V_s)
//! (X: scalar units, V: vector units over r mod 4). Every merge below replaces a set of atoms by their
//! weighted mean, which can only raise S (the integrand is concave in P, in V and in y = <P, V>), and
//! every canonicalisation applies an affine map of Z/4 under which the V law is invariant.
//! Floats (f64) with outward rounding (see up/dn below): masses are lower bounds, survivor values, h and kappa
//! upper bounds, so `job` returns parts A, B with S <= 1/2 - A/2 + B; form that sum exactly.
//!
//! profconv phist SIGMA ALAW SEED KNU Q THREADS OUT [LIMIT]  pair sigma x A: check the nu histogram
//!                                                       against SEED mod 2^128, write P cells
//! profconv phistjob SIGMA ALAW - KNU Q THREADS - HI LO   pool job: sigma orbits [LO,HI) -> JSON raw cells
//! profconv apply PCELLS VEC K Q OUT [THREADS]                   units applied to the joint state P o V, law of y
//! profconv seed SEED M0PRIMES OUT                        seed histogram as a y law (exact nu)
//! profconv eval YLAW ATOMS KAPPA                         S from a y law and romconv atoms of X
//! profconv job PCELLS LO HI VEC ATOMS KAPPA K Q           pool job: cells [LO,HI) -> JSON parts of S
//! profconv check                                         known answer (6.4/17), for pool workers
use std::collections::HashMap;
use std::fs::File;
use std::hash::{BuildHasherDefault, Hasher};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};

const H: usize = 4;

// Outward rounding, always on (the certified bound): every mass is a lower bound, every survivor value,
// h and kappa an upper bound. A mass deficit only raises S (S = 1/2 - sum q m (1/2 - kappa h y)_+), and a
// merged state is the exact weighted mean of the lower-bound masses, raised: both upper-sided.
#[inline]
fn up(x: f64) -> f64 {
    x.next_up()
}
#[inline]
fn dn(x: f64) -> f64 {
    if x <= 0.0 {
        0.0
    } else {
        x.next_down()
    }
}

#[derive(Default)]
struct Fx(u64);
impl Hasher for Fx {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, _: &[u8]) {
        unreachable!()
    }
    fn write_u64(&mut self, x: u64) {
        let h = x.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        self.0 = h ^ (h >> 31);
    }
}
type FxMap<V> = HashMap<u64, V, BuildHasherDefault<Fx>>;

/// The 8 affine maps s -> u s + t of Z/4.
fn perms() -> Vec<[usize; H]> {
    let mut v = Vec::new();
    for u in [1usize, 3] {
        for t in 0..H {
            v.push(std::array::from_fn(|s| (u * s + t) % H));
        }
    }
    v
}

struct Sigma {
    key: Vec<u32>,
    w: Vec<u128>,
    primes: Vec<i32>,
}

fn load_sigma(path: &str) -> Sigma {
    let mut b = Vec::new();
    File::open(path)
        .expect("sigma")
        .read_to_end(&mut b)
        .unwrap();
    assert_eq!(&b[0..8], b"SIGMA02\0");
    let rd8 = |o: usize| u64::from_le_bytes(b[o..o + 8].try_into().unwrap());
    let np = rd8(48) as usize;
    let mut o = 56;
    let primes: Vec<i32> = (0..np)
        .map(|i| i32::from_le_bytes(b[o + 4 * i..o + 4 * i + 4].try_into().unwrap()))
        .collect();
    o += 4 * np;
    let n = rd8(o) as usize;
    o += 8;
    let key = (0..n)
        .map(|i| u32::from_le_bytes(b[o + 4 * i..o + 4 * i + 4].try_into().unwrap()))
        .collect();
    o += 4 * n;
    let w = (0..n)
        .map(|i| u128::from_le_bytes(b[o + 16 * i..o + 16 * i + 16].try_into().unwrap()))
        .collect();
    Sigma { key, w, primes }
}

fn read_lines(path: &str) -> Vec<String> {
    BufReader::new(File::open(path).expect(path))
        .lines()
        .map(|l| l.unwrap())
        .collect()
}

fn parse_u128_wrapping(s: &str) -> u128 {
    s.bytes().fold(0u128, |a, c| {
        a.wrapping_mul(10).wrapping_add((c - b'0') as u128)
    })
}

/// log cell of a positive integer: exact below 2^k, else bit length + top k mantissa bits (offset by
/// 2^(k+5) so the two ranges cannot collide).
fn int_cell(x: u64, k: u32) -> u64 {
    if k == 0 || x < (1 << k) {
        return x;
    }
    // bit length above the mantissa bits; the result stays below 2^32 (it is shifted by 32 into the key)
    let l = 64 - x.leading_zeros();
    (1 << (k + 5)) + (((l as u64) << k) | ((x >> (l - 1 - k)) & ((1 << k) - 1)))
}

fn b64(b: &[u8]) -> String {
    const T: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut o = String::with_capacity(b.len().div_ceil(3) * 4);
    for c in b.chunks(3) {
        let n = (c[0] as u32) << 16
            | (*c.get(1).unwrap_or(&0) as u32) << 8
            | *c.get(2).unwrap_or(&0) as u32;
        for i in 0..4 {
            o.push(if i <= c.len() {
                T[(n >> (18 - 6 * i)) as usize & 63] as char
            } else {
                '='
            });
        }
    }
    o
}

fn write_f64s(path: &str, rows: &[[f64; 5]], width: usize) {
    let mut o = BufWriter::new(File::create(path).unwrap());
    o.write_all(&(rows.len() as u64).to_le_bytes()).unwrap();
    o.write_all(&(width as u64).to_le_bytes()).unwrap();
    for r in rows {
        for x in &r[..width] {
            o.write_all(&x.to_le_bytes()).unwrap();
        }
    }
}

fn read_f64s(path: &str) -> (usize, Vec<f64>) {
    let mut b = Vec::new();
    File::open(path).expect(path).read_to_end(&mut b).unwrap();
    let n = u64::from_le_bytes(b[0..8].try_into().unwrap()) as usize;
    let width = u64::from_le_bytes(b[8..16].try_into().unwrap()) as usize;
    let v: Vec<f64> = b[16..]
        .as_chunks::<8>()
        .0
        .iter()
        .map(|c| f64::from_le_bytes(*c))
        .collect();
    assert_eq!(v.len(), n * width);
    (width, v)
}

fn phist(a: &[String], json: bool) {
    let sg = load_sigma(&a[0]);
    let al = read_lines(&a[1]);
    let knu: u32 = a[3].parse().unwrap();
    let q: u32 = a[4].parse().unwrap();
    let threads: usize = a[5].parse().unwrap();
    let limit = a
        .get(7)
        .map(|x| x.parse::<usize>().unwrap())
        .unwrap_or(sg.key.len())
        .min(sg.key.len());
    let start = a
        .get(8)
        .map(|x| x.parse::<usize>().unwrap())
        .unwrap_or(0)
        .min(limit);
    let mb: f64 = sg.primes.iter().fold(1.0, |m, &p| up(m * p as f64));
    let mut hd = al[0].split_whitespace();
    let na: usize = hd.next().unwrap().parse().unwrap();
    let ma: f64 = up(hd.next().unwrap().parse().unwrap());
    let mut beta = Vec::with_capacity(na);
    let mut wa = Vec::with_capacity(na);
    for l in &al[1..=na] {
        let v: Vec<u64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
        beta.push([v[0] as u32, v[1] as u32, v[2] as u32, v[3] as u32]);
        wa.push(v[4]);
    }
    let ps = perms();
    let tmax = 65536usize;
    let t0 = std::time::Instant::now();
    let results: Vec<(Vec<u128>, FxMap<[f64; 7]>, f64)> = std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads)
            .map(|tid| {
                let (sg, beta, wa, ps) = (&sg, &beta, &wa, &ps);
                sc.spawn(move || {
                    let mut hm = vec![0u128; tmax + 1];
                    let mut map: FxMap<[f64; 7]> = FxMap::default();
                    let mut zero = 0.0f64;
                    let mut i = start + tid;
                    while i < limit {
                        let k = sg.key[i];
                        let s = [k & 255, (k >> 8) & 255, (k >> 16) & 255, k >> 24];
                        let ws = sg.w[i];
                        let wsf = dn(dn(ws as f64) / mb);
                        for j in 0..beta.len() {
                            let b = beta[j];
                            let p = [s[0] * b[0], s[1] * b[1], s[2] * b[2], s[3] * b[3]];
                            let nu = p[0] + p[1] + p[2] + p[3];
                            hm[nu as usize] =
                                hm[nu as usize].wrapping_add(ws.wrapping_mul(wa[j] as u128));
                            let w = dn(wsf * dn(dn(wa[j] as f64) / ma));
                            if nu == 0 {
                                zero = dn(zero + w);
                                continue;
                            }
                            let qv: [u32; H] =
                                std::array::from_fn(|t| (2 * p[t] * q + nu) / (2 * nu));
                            let (mut best, mut bi) = (0u64, 0usize);
                            for (pi, pm) in ps.iter().enumerate() {
                                let mut im = [0u32; H];
                                for t in 0..H {
                                    im[pm[t]] = qv[t];
                                }
                                let key = ((im[0] as u64) << 24)
                                    | ((im[1] as u64) << 16)
                                    | ((im[2] as u64) << 8)
                                    | im[3] as u64;
                                if pi == 0 || key > best {
                                    best = key;
                                    bi = pi;
                                }
                            }
                            let e = map
                                .entry((int_cell(nu as u64, knu) << 32) | best)
                                .or_insert([0.0, 0.0, 0.0, 0.0, 0.0, f64::MAX, 0.0]);
                            e[0] = dn(e[0] + w);
                            e[5] = e[5].min(nu as f64);
                            e[6] = e[6].max(nu as f64);
                            for t in 0..H {
                                e[1 + ps[bi][t]] = up(e[1 + ps[bi][t]] + up(w * p[t] as f64));
                            }
                        }
                        i += threads;
                        if tid == 0 && (i / threads).is_multiple_of(200_000) {
                            eprintln!(
                                "sigma {} / {}  cells {}  {:.0}s",
                                i,
                                limit,
                                map.len(),
                                t0.elapsed().as_secs_f64()
                            );
                        }
                    }
                    (hm, map, zero)
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut hm = vec![0u128; tmax + 1];
    let mut map: FxMap<[f64; 7]> = FxMap::default();
    let mut zero = 0.0;
    for (h, m, z) in results {
        for (x, y) in hm.iter_mut().zip(h) {
            *x = x.wrapping_add(y);
        }
        for (k, v) in m {
            let e = map
                .entry(k)
                .or_insert([0.0, 0.0, 0.0, 0.0, 0.0, f64::MAX, 0.0]);
            e[0] = dn(e[0] + v[0]);
            for t in 1..5 {
                e[t] = up(e[t] + v[t]);
            }
            e[5] = e[5].min(v[5]);
            e[6] = e[6].max(v[6]);
        }
        zero = dn(zero + z);
    }
    if json {
        // pool job: the raw cells (key, w, sums of w P_s, min nu, max nu) as base64, the nu histogram mod 2^128
        let mut raw = Vec::with_capacity(map.len() * 64);
        for (k, v) in &map {
            raw.extend_from_slice(&k.to_le_bytes());
            for x in v {
                raw.extend_from_slice(&x.to_le_bytes());
            }
        }
        let hms: Vec<String> = (0..=tmax)
            .filter(|&n| hm[n] != 0)
            .map(|n| format!("[{n},\"{}\"]", hm[n]))
            .collect();
        println!("{{\"lo\":{start},\"hi\":{limit},\"zero\":{zero:e},\"ncells\":{},\"hm\":[{}],\"cells\":\"{}\"}}", map.len(), hms.join(","), b64(&raw));
        return;
    }
    // known answer: the seed histogram, mod 2^128 (only meaningful for the full sigma law)
    if limit == sg.key.len() && start == 0 {
        let mut seed = vec![0u128; tmax + 1];
        for l in read_lines(&a[2]) {
            let mut it = l.split_whitespace();
            let nu: usize = it.next().unwrap().parse().unwrap();
            seed[nu] = parse_u128_wrapping(it.next().unwrap());
        }
        let bad = (0..=tmax).filter(|&n| seed[n] != hm[n]).count();
        eprintln!(
            "seed histogram check mod 2^128: {} bins differ (of {})",
            bad,
            seed.iter().filter(|&&c| c != 0).count()
        );
        assert_eq!(bad, 0, "nu histogram != seed histogram");
    }
    // guard: a cell holds nu values within one log cell (relative spread below 2^-(K-1)), or exact nu
    let spread = map
        .values()
        .map(|v| (v[6] - v[5]) / v[5])
        .fold(0.0f64, f64::max);
    eprintln!("max relative nu spread in a cell {spread:.3e}");
    assert!(
        spread <= (2f64).powi(1 - knu as i32),
        "nu cells merge different nu ranges"
    );
    let mut rows: Vec<[f64; 5]> = map
        .values()
        .map(|v| {
            [
                v[0],
                up(v[1] / v[0]),
                up(v[2] / v[0]),
                up(v[3] / v[0]),
                up(v[4] / v[0]),
            ]
        })
        .collect();
    rows.push([zero, 0.0, 0.0, 0.0, 0.0]);
    rows.sort_by(|x, y| {
        (x[1] + x[2] + x[3] + x[4])
            .partial_cmp(&(y[1] + y[2] + y[3] + y[4]))
            .unwrap()
    });
    let tw: f64 = rows.iter().map(|r| r[0]).sum();
    eprintln!(
        "P cells {}  total weight {:.17}  {:.0}s",
        rows.len(),
        tw,
        t0.elapsed().as_secs_f64()
    );
    write_f64s(&a[6], &rows, 5);
}

/// Sum cell (K mantissa bits of y) and canonical quantized shares; returns (key, index of the map).
fn state_key(u: &[f64; H], k: u32, q: f64, ps: &[[usize; H]]) -> (u64, usize) {
    let y = u[0] + u[1] + u[2] + u[3];
    let qv: [u64; H] = std::array::from_fn(|s| (u[s] / y * q).round() as u64);
    let (mut best, mut bi) = (0u64, 0usize);
    for (pi, pm) in ps.iter().enumerate() {
        let mut im = [0u64; H];
        for t in 0..H {
            im[pm[t]] = qv[t];
        }
        let key = (im[0] << 24) | (im[1] << 16) | (im[2] << 8) | im[3];
        if pi == 0 || key > best {
            best = key;
            bi = pi;
        }
    }
    (((y.to_bits() >> (52 - k)) << 32) | best, bi)
}

fn read_vec_units(path: &str) -> Vec<Vec<[f64; 5]>> {
    let lines = read_lines(path);
    let n: usize = lines[0].trim().parse().unwrap();
    let mut li = 1;
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        let m: usize = lines[li]
            .split_whitespace()
            .next()
            .unwrap()
            .parse()
            .unwrap();
        out.push(
            lines[li + 1..li + 1 + m]
                .iter()
                .map(|l| {
                    // the file holds nearest roundings: widen one ulp outward
                    let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
                    [dn(v[0]), up(v[1]), up(v[2]), up(v[3]), up(v[4])]
                })
                .collect(),
        );
        li += 1 + m;
    }
    out
}

/// P cells -> (mass with P = 0, states with P != 0).
fn split_zero(pv: &[f64]) -> (f64, Vec<[f64; 5]>) {
    let mut zero = 0.0;
    let mut st = Vec::new();
    for c in pv.as_chunks::<5>().0 {
        if c[1] + c[2] + c[3] + c[4] == 0.0 {
            zero += c[0];
        } else {
            st.push([c[0], c[1], c[2], c[3], c[4]]);
        }
    }
    (zero, st)
}

/// Apply vector units one by one to the joint state u = P o V, merging states in (sum cell, canonical
/// share cell); threaded: each thread expands a chunk of states into `threads` shard maps by key, then
/// shard j of every thread is merged by thread j.
fn apply_units(
    mut st: Vec<[f64; 5]>,
    units: &[Vec<[f64; 5]>],
    k: u32,
    q: f64,
    threads: usize,
    verbose: bool,
) -> Vec<[f64; 5]> {
    let ps = perms();
    let t0 = std::time::Instant::now();
    for (ui, tab) in units.iter().enumerate() {
        // each thread expands a chunk of states into `threads` shard maps (by key), then shard j of
        // every thread is merged by thread j
        let chunk = st.len().div_ceil(threads).max(1);
        let shards: Vec<Vec<FxMap<[f64; 5]>>> = std::thread::scope(|sc| {
            let hs: Vec<_> = st
                .chunks(chunk)
                .map(|part| {
                    let ps = &ps;
                    sc.spawn(move || {
                        let mut maps: Vec<FxMap<[f64; 5]>> =
                            (0..threads).map(|_| FxMap::default()).collect();
                        for s in part {
                            for t in tab {
                                let u: [f64; H] = std::array::from_fn(|i| up(s[1 + i] * t[1 + i]));
                                let w = dn(s[0] * t[0]);
                                // a weight that underflowed to 0 (mass below 1e-300) would give 0/0 below
                                if w == 0.0 {
                                    continue;
                                }
                                let (key, bi) = state_key(&u, k, q, ps);
                                let sh = (key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 40) as usize
                                    % threads;
                                let e = maps[sh].entry(key).or_insert([0.0; 5]);
                                e[0] = dn(e[0] + w);
                                for i in 0..H {
                                    e[1 + ps[bi][i]] = up(e[1 + ps[bi][i]] + up(w * u[i]));
                                }
                            }
                        }
                        maps
                    })
                })
                .collect();
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        });
        let mut by_shard: Vec<Vec<FxMap<[f64; 5]>>> = (0..threads).map(|_| Vec::new()).collect();
        for maps in shards {
            for (j, m) in maps.into_iter().enumerate() {
                by_shard[j].push(m);
            }
        }
        st = std::thread::scope(|sc| {
            let hs: Vec<_> = by_shard
                .into_iter()
                .map(|ms| {
                    sc.spawn(move || {
                        let mut it = ms.into_iter();
                        let mut m = it.next().unwrap_or_default();
                        for o in it {
                            for (kk, v) in o {
                                let e = m.entry(kk).or_insert([0.0; 5]);
                                e[0] = dn(e[0] + v[0]);
                                for i in 1..5 {
                                    e[i] = up(e[i] + v[i]);
                                }
                            }
                        }
                        m.into_values()
                            .filter(|e| e[0] > 0.0)
                            .map(|e| {
                                [
                                    e[0],
                                    up(e[1] / e[0]),
                                    up(e[2] / e[0]),
                                    up(e[3] / e[0]),
                                    up(e[4] / e[0]),
                                ]
                            })
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
        });
        if verbose && ((ui + 1) % 50 == 0 || ui + 1 == units.len()) {
            eprintln!(
                "unit {} states {}  {:.0}s",
                ui + 1,
                st.len(),
                t0.elapsed().as_secs_f64()
            );
        }
    }
    st
}

/// y law (value, mass) of the states, the P = 0 mass as y = 0.
fn y_rows(zero: f64, st: &[[f64; 5]]) -> Vec<(f64, f64)> {
    let mut ys: Vec<(f64, f64)> = vec![(0.0, zero)];
    ys.extend(
        st.iter()
            .map(|s| (up(up(up(s[1] + s[2]) + s[3]) + s[4]), s[0])),
    );
    ys.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
    ys
}

fn apply(a: &[String]) {
    let (pw, pv) = read_f64s(&a[0]);
    assert_eq!(pw, 5);
    let units = read_vec_units(&a[1]);
    let threads: usize = a.get(5).map(|x| x.parse().unwrap()).unwrap_or(1);
    let (zero, st) = split_zero(&pv);
    let st = apply_units(
        st,
        &units,
        a[2].parse().unwrap(),
        a[3].parse().unwrap(),
        threads,
        true,
    );
    let ys = y_rows(zero, &st);
    let rows: Vec<[f64; 5]> = ys.iter().map(|&(y, w)| [y, w, 0.0, 0.0, 0.0]).collect();
    eprintln!(
        "y rows {}  weight {:.17}",
        rows.len(),
        ys.iter().map(|r| r.1).sum::<f64>()
    );
    write_f64s(&a[4], &rows, 2);
}

fn seed(a: &[String]) {
    let m0: f64 = a[1].split(',').map(|x| x.parse::<f64>().unwrap()).product();
    let mut rows: Vec<[f64; 5]> = Vec::new();
    for l in read_lines(&a[0]) {
        let mut it = l.split_whitespace();
        let nu: f64 = it.next().unwrap().parse().unwrap();
        let c: f64 = it.next().unwrap().parse().unwrap();
        rows.push([nu, c / m0, 0.0, 0.0, 0.0]);
    }
    rows.sort_by(|x, y| x[0].partial_cmp(&y[0]).unwrap());
    let tw: f64 = rows.iter().map(|r| r[1]).sum();
    eprintln!("seed rows {}  weight {:.17}", rows.len(), tw);
    write_f64s(&a[2], &rows, 2);
}

fn read_atoms(path: &str) -> Vec<(f64, f64)> {
    let one = (2f64).powi(62);
    let mut lines = BufReader::new(File::open(path).expect(path)).lines();
    let hd = lines.next().unwrap().unwrap();
    let nat: usize = hd.split_whitespace().nth(1).unwrap().parse().unwrap();
    let at: Vec<(f64, f64)> = lines
        .map(|l| {
            let l = l.unwrap();
            let mut it = l.split_whitespace();
            let h = up(it.next().unwrap().parse::<u64>().unwrap() as f64) / one;
            (
                h,
                dn(it.next().unwrap().parse::<u64>().unwrap() as f64) / one,
            )
        })
        .collect();
    assert_eq!(at.len(), nat);
    at
}

/// (A, B, atom mass) with S = 1/2 - A/2 + B an upper bound (outward rounding). Exactly
/// S = 1/2 - sum_j q_j sum_y m (1/2 - kappa h_j y)_+; with (x)_+ >= x on the y <= t_j part and >= 0 elsewhere,
/// D_j = p0/2 - kappa h_j p1 (p0 = mass, p1 = mass*y below t_j) is a lower bound of the inner sum for any t_j, so
/// D_j is rounded down (p0 down, p1 up), floored at 0, and A = 2 sum q_j D_j (down), B = 0. Additive over disjoint
/// parts of the y law (sorted ys). The atom mass is a plain sum (diagnostic).
fn eval_parts(ys: &[(f64, f64)], atoms: &[(f64, f64)], kappa: f64) -> (f64, f64, f64) {
    let n = ys.len();
    let (mut p0, mut p1) = (vec![0.0f64; n + 1], vec![0.0f64; n + 1]);
    for i in 0..n {
        p0[i + 1] = dn(p0[i] + ys[i].1);
        p1[i + 1] = up(p1[i] + up(ys[i].1 * ys[i].0));
    }
    let (mut sd, mut sw) = (0.0f64, 0.0f64);
    for &(h, q) in atoms {
        let kh = up(kappa * h);
        let idx = ys.partition_point(|y| y.0 <= 0.5 / kh);
        let d = (p0[idx] / 2.0) - up(kh * p1[idx]);
        let d = if d > 0.0 { d.next_down() } else { 0.0 };
        sd = dn(sd + dn(q * d));
        sw += q;
    }
    (2.0 * sd, 0.0, sw)
}

fn eval(a: &[String]) {
    let (w, v) = read_f64s(&a[0]);
    assert_eq!(w, 2);
    let mut ys: Vec<(f64, f64)> = v.as_chunks::<2>().0.iter().map(|c| (c[0], c[1])).collect();
    ys.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
    let kappa: f64 = up(std::fs::read_to_string(&a[2])
        .unwrap()
        .lines()
        .next()
        .unwrap()
        .trim()
        .parse()
        .unwrap());
    let atoms = read_atoms(&a[1]);
    let (sa, sb, sw) = eval_parts(&ys, &atoms, kappa);
    let ptot: f64 = ys.iter().map(|y| y.1).sum();
    println!(
        "S {:.17}  (y weight {:.17}, atom weight {:.17}, y cells {}, atoms {})",
        0.5 - 0.5 * sa + sb,
        ptot,
        sw,
        ys.len(),
        atoms.len()
    );
}

/// Pool job: P cells [LO, HI) through the units, then the additive parts of S (one JSON line).
fn job(a: &[String]) {
    let (pw, pv) = read_f64s(&a[0]);
    assert_eq!(pw, 5);
    let (lo, hi): (usize, usize) = (a[1].parse().unwrap(), a[2].parse().unwrap());
    let hi = hi.min(pv.len() / 5);
    let units = read_vec_units(&a[3]);
    let atoms = read_atoms(&a[4]);
    let kappa: f64 = up(a[5].parse().unwrap());
    let (k, q): (u32, f64) = (a[6].parse().unwrap(), a[7].parse().unwrap());
    let (zero, st) = split_zero(&pv[5 * lo.min(hi)..5 * hi]);
    let mass: f64 = zero + st.iter().map(|s| s[0]).sum::<f64>();
    let st = apply_units(st, &units, k, q, 1, false);
    let ys = y_rows(zero, &st);
    let (sa, sb, sw) = eval_parts(&ys, &atoms, kappa);
    println!("{{\"a\":{sa:e},\"b\":{sb:e},\"atom_mass\":{sw:e},\"mass\":{mass:e},\"cells\":{},\"states\":{}}}", hi - lo.min(hi), st.len());
}

/// Known answer: one cell P = (4,0,0,0), one unit q=17 (order 8, g=4): y = 4 w.p. 15/17, 2 w.p. 2/17;
/// kappa = 0.1, X = 1: S = (15*0.4 + 2*0.2)/17 = 6.4/17 (Jensen would give 0.35).
fn check() {
    let st = vec![[1.0, 4.0, 0.0, 0.0, 0.0]];
    let mut tab = vec![[9.0 / 17.0, 1.0, 1.0, 1.0, 1.0]];
    for c in 0..H {
        let mut v = [2.0 / 17.0, 1.0, 1.0, 1.0, 1.0];
        v[1 + c] = 0.5;
        tab.push(v);
    }
    let st = apply_units(st, &[tab], 20, 64.0, 2, false);
    let (sa, sb, _) = eval_parts(&y_rows(0.0, &st), &[(1.0, 1.0)], 0.1);
    let s = 0.5 - 0.5 * sa + sb;
    let want = 6.4 / 17.0;
    println!("{{\"S\":{s:e},\"want\":{want:e}}}");
    // outward rounding: at or slightly above the exact value
    if !(s >= want && s - want < 1e-14) {
        std::process::exit(1);
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a[0].as_str() {
        "phist" => phist(&a[1..], false),
        "phistjob" => phist(&a[1..], true),
        "job" => job(&a[1..]),
        "check" => check(),
        "seed" => seed(&a[1..]),
        "apply" => apply(&a[1..]),
        "eval" => eval(&a[1..]),
        c => panic!("unknown command {c}"),
    }
}
