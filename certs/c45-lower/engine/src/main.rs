//! romlow: the commands behind the L_4S lower bound.
//!   romlow tails IN.json OUT.json            lower bounds for classes (a) and (b) of R0
//!   romlow r0c IN.json X T1                  lower bound from primes q < X with order > T1
//!   romlow r0up ELL X H LMAX [THREADS]        rigorous upper bound for the R0 sum over m coprime to ELL ("-": all m)
//!   romlow l4s-groups [I...]                  per slice group: exact states and known-answer checks
//!   romlow l4s-bg X H LMAX [THREADS [Y]]      tail theta and the weights B_g^eff for g | P_base (JSON)
//!   romlow l4s-run IN.json                    the cell bound d (JSON); "dump" in IN writes the final cells
//!   romlow l4s-check IN.json                  brute force vs the engine (merges off) on a small modulus
use romanoff::tails;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let rd = |i: usize| std::fs::File::open(&a[i]).expect("input");
    let t0 = std::time::Instant::now();
    match a.get(1).map(|s| s.as_str()) {
        Some("tails") => {
            let inp: tails::TailsIn = serde_json::from_reader(rd(2)).expect("json");
            let out = serde_json::to_string(&tails::run(&inp)).expect("serialize");
            std::fs::write(&a[3], out).expect("write");
            eprintln!("tails done in {:.1} s", t0.elapsed().as_secs_f64());
        }
        Some("r0c") => {
            // romlow r0c TAILS_IN X T1: lower bound for R0 class (c) from primes q < X with ord_q(2) > T1
            let inp: tails::TailsIn = serde_json::from_reader(rd(2)).expect("json");
            let (x, t1): (u64, u64) = (a[3].parse().unwrap(), a[4].parse().unwrap());
            let (lo, n, crude) = tails::r0c_lower(&inp, x, t1);
            println!("{{\"x\": {x}, \"t1\": {t1}, \"n\": {n}, \"r0c_lo\": {lo:e}, \"crude\": {crude:e}}}");
        }
        Some("r0up") => {
            // romlow r0up ELL X H LMAX [THREADS]: rigorous upper bound for the R0 sum over m coprime to ELL (comma
            // list, "-" for none); THREADS 1 for one core
            let ell: Vec<u64> =
                if a[2] == "-" || a[2].is_empty() { vec![] } else { a[2].split(',').map(|s| s.parse().unwrap()).collect() };
            let th: usize = a.get(6).map_or(0, |s| s.parse().unwrap());
            let pool = rayon::ThreadPoolBuilder::new().num_threads(th).build().unwrap();
            let r = pool.install(|| {
                romanoff::r0up::run(&ell, a[3].parse().unwrap(), a[4].parse().unwrap(), a[5].parse().unwrap())
            });
            println!("{}", serde_json::to_string(&r).unwrap());
            eprintln!("r0up done in {:.1} s", t0.elapsed().as_secs_f64());
        }
        Some("l4s-groups") => {
            // romlow l4s-groups [I...]: per slice group, the number of exact states and the known-answer checks
            // (counts sum to the product of the primes; E[|S_r|/n] = prod (1 - 1/q))
            let idx: Vec<usize> = if a.len() > 2 { a[2..].iter().map(|s| s.parse().unwrap()).collect() } else { (0..10).collect() };
            for i in idx {
                let (n, m, ps, _) = romanoff::l4s::GROUPS[i];
                let st = romanoff::l4s::group_states(&romanoff::l4s::Spec::l4s(), i);
                let tot: u128 = st.iter().map(|s| s.cnt).sum();
                let prod: u128 = ps.iter().map(|&q| q as u128).product();
                let es: f64 = st.iter().map(|s| s.cnt as f64 * s.s.iter().sum::<u32>() as f64).sum::<f64>()
                    / prod as f64 / (4 * n) as f64;
                let want: f64 = ps.iter().map(|&q| 1.0 - 1.0 / q as f64).product();
                println!("H{n} m={m} states={} sum_ok={} E[s]={es:.15} want={want:.15} ({:.1} s)", st.len(), tot == prod,
                    t0.elapsed().as_secs_f64());
            }
        }
        Some("l4s-bg") => {
            // romlow l4s-bg X H LMAX [THREADS [Y]] computes r0up for m coprime to L_4S and class-(a) weights.
            // For Y > 0, b_eff includes upper bounds for retained class-(b) terms with q < Y.
            // The vector bb is local. Only q >= Y remains in r0up's beta.
            let ell = romanoff::l4s::all_primes();
            let th: usize = a.get(5).map_or(0, |s| s.parse().unwrap());
            let y: u64 = a.get(6).map_or(0, |s| s.parse().unwrap());
            let (h, lmax): (u64, u64) = (a[3].parse().unwrap(), a[4].parse().unwrap());
            let pool = rayon::ThreadPoolBuilder::new().num_threads(th).build().unwrap();
            let (r, w) = pool.install(|| romanoff::r0up::run_w(&ell, a[2].parse().unwrap(), h, lmax, y));
            let mut bg = romanoff::l4s::class_a_bg(&w);
            let bb = if y > 0 { pool.install(|| romanoff::l4s::class_b_bg(&w, y, h, lmax)) } else { vec![0.0; bg.len()] };
            for (b, x) in bg.iter_mut().zip(&bb) {
                b.b_eff = (b.b_eff + x).next_up();
            }
            let beta_exact: f64 = bg.iter().zip(&bb).map(|(b, x)| x / b.g as f64).sum();
            let r0a: f64 = bg.iter().map(|b| b.b / b.g as f64).sum();
            let r0a_eff: f64 = bg.iter().map(|b| b.b_eff / b.g as f64).sum();
            let out = serde_json::json!({"r0up": r, "r0a_cop": r0a, "r0a_eff": r0a_eff, "y": y, "beta_exact": beta_exact, "bg": bg});
            println!("{out}");
            eprintln!("l4s-bg done in {:.1} s", t0.elapsed().as_secs_f64());
        }
        Some("l4s-run") => {
            // romlow l4s-run IN.json: the Jensen-cell bound on L_4S (l4s::RunIn), JSON to stdout
            let inp: romanoff::l4s::RunIn = serde_json::from_reader(rd(2)).expect("json");
            println!("{}", serde_json::to_string(&romanoff::l4s::run(&inp)).unwrap());
        }
        Some("l4s-check") => {
            // romlow l4s-check IN.json: brute force vs the cell engine (merges off) on a small spec
            let inp: romanoff::l4s::RunIn = serde_json::from_reader(rd(2)).expect("json");
            let e = romanoff::l4s::run(&inp);
            let (b, fold) = romanoff::l4s::brute_fold(&inp);
            println!("{}", serde_json::json!({"engine": e.d, "brute": b, "diff": e.d - b, "e_a": e.e_a, "fold_worst": fold}));
        }
        _ => eprintln!("usage: romlow tails|r0c|r0up|l4s-groups|l4s-bg|l4s-run|l4s-check ..."),
    }
}
