//! romlow: Romanoff lower-bound kernels.
//!   romlow tails IN.json OUT.json        singular-series bounds (B_g, R0 parts)
//!   romlow enum IN.json OUT.json         exact class sums, all cores
//!   romlow job IN.json I0 I1 [ORB]       base orbits [I0, I1) on one thread, JSON to stdout (pool job); ORB = the
//!                                        `orbits` file of IN, so the job skips building the pattern table
//!   romlow orbits IN.json OUT            the base-orbit list (32 bytes per orbit)
//!   romlow norb IN.json                  number of base orbits
//!   romlow check                         known answer: enumerator == brute force (pool check)
#[cfg(target_env = "musl")]
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

use romanoff::{enumerate, tails};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let rd = |i: usize| std::fs::File::open(&a[i]).expect("input");
    let t0 = std::time::Instant::now();
    match a.get(1).map(|s| s.as_str()) {
        Some("check") => match enumerate::self_check() {
            Ok(s) => println!("{s}"),
            Err(e) => {
                eprintln!("{e}");
                std::process::exit(1)
            }
        },
        Some("job") => {
            let mut inp: enumerate::EnumIn = serde_json::from_reader(rd(2)).expect("json");
            inp.orbit_range = Some((a[3].parse().unwrap(), a[4].parse().unwrap()));
            let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
            let orb = a.get(5).map(|f| enumerate::orbits_from_bytes(&std::fs::read(f).expect("orbits")));
            let out = pool.install(|| enumerate::run_on(&inp, orb.as_deref()));
            println!("{}", serde_json::to_string(&out).unwrap());
        }
        Some("r0large") => {
            // romlow r0large X TMIN: sum over primes q < X with ord_q(2) > TMIN of 1/((q-2) ord_q(2))
            let (x, tmin): (u64, u64) = (a[2].parse().unwrap(), a[3].parse().unwrap());
            let (lo, hi, n) = romanoff::r0::large_order_sum(x, tmin);
            println!("{{\"x\": {x}, \"tmin\": {tmin}, \"n\": {n}, \"lo\": {lo:e}, \"hi\": {hi:e}}}");
        }
        Some("r0c") => {
            // romlow r0c TAILS_IN X T1: lower bound for R0 class (c) from primes q < X with ord_q(2) > T1
            let inp: tails::TailsIn = serde_json::from_reader(rd(2)).expect("json");
            let (x, t1): (u64, u64) = (a[3].parse().unwrap(), a[4].parse().unwrap());
            let (lo, n, crude) = tails::r0c_lower(&inp, x, t1);
            println!("{{\"x\": {x}, \"t1\": {t1}, \"n\": {n}, \"r0c_lo\": {lo:e}, \"crude\": {crude:e}}}");
        }
        Some("r0states") => {
            let inp: tails::TailsIn = serde_json::from_reader(rd(2)).expect("json");
            std::fs::write(&a[3], serde_json::to_string(&tails::r0a_states(&inp)).unwrap()).expect("write");
        }
        Some("r0up") => {
            // romlow r0up ELL X H LMAX [THREADS] [BASE]: rigorous upper bound for the R0 sum over m coprime to ELL
            // (comma list, "-" for none) and to BASE (default 2, orders of BASE); THREADS 1 for a pool job (one slot)
            let ell: Vec<u64> =
                if a[2] == "-" || a[2].is_empty() { vec![] } else { a[2].split(',').map(|s| s.parse().unwrap()).collect() };
            let th: usize = a.get(6).map_or(0, |s| s.parse().unwrap());
            let pool = rayon::ThreadPoolBuilder::new().num_threads(th).build().unwrap();
            let r = pool.install(|| {
                let b: u64 = a.get(7).map_or(2, |s| s.parse().unwrap());
                romanoff::r0up::run_wb(&ell, a[3].parse().unwrap(), a[4].parse().unwrap(), a[5].parse().unwrap(), 0, b).0
            });
            println!("{}", serde_json::to_string(&r).unwrap());
            eprintln!("r0up done in {:.1} s", t0.elapsed().as_secs_f64());
        }
        Some("norb") => {
            let inp: enumerate::EnumIn = serde_json::from_reader(rd(2)).expect("json");
            println!("{}", enumerate::base_orbits(&inp).len());
        }
        Some("orbits") => {
            let inp: enumerate::EnumIn = serde_json::from_reader(rd(2)).expect("json");
            std::fs::write(&a[3], enumerate::orbits_to_bytes(&enumerate::base_orbits(&inp))).expect("write");
        }
        Some(cmd @ ("tails" | "enum")) => {
            let out = if cmd == "tails" {
                serde_json::to_string(&tails::run(&serde_json::from_reader(rd(2)).expect("json")))
            } else {
                serde_json::to_string(&enumerate::run(&serde_json::from_reader(rd(2)).expect("json")))
            }
            .expect("serialize");
            std::fs::write(&a[3], out).expect("write");
            eprintln!("{cmd} done in {:.1} s", t0.elapsed().as_secs_f64());
        }
        _ => {
            eprintln!("usage: romlow (tails|enum) IN OUT | job IN I0 I1 [ORB] | orbits IN OUT | norb IN | check");
            std::process::exit(2)
        }
    }
}
