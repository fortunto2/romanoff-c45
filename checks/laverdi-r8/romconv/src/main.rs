//! Law of H = product of independent unit factors (Romanoff C45, Giraudin/LaVerdi averaging).
//! Input: units.py output. Fixed point 2^62: weights rounded down (lost weight is charged 1/2
//! by evalS.py), values rounded up, atoms in one logarithmic cell (bit length + top K mantissa
//! bits) merged to their weighted mean rounded up (a Jensen step, can only enlarge S).
//! Usage: romconv K < units.txt > atoms.txt   Output: "nprimes natoms", then "h w" lines.
use std::io::{self, BufWriter, Read, Write};

const E: u32 = 62;
const ONE: u64 = 1 << E;

fn main() {
    let k: u32 = std::env::args().nth(1).expect("K").parse().expect("K int");
    let mut s = String::new();
    io::stdin().lock().read_to_string(&mut s).unwrap();
    let mut it = s.split_ascii_whitespace().map(|t| t.parse::<u64>().expect("int"));
    let nunits = it.next().unwrap();
    let nprimes = it.next().unwrap();
    let cell = |h: u64| -> usize {
        if h == 0 {
            return 0;
        }
        let l = 64 - h.leading_zeros();
        let mant = if l - 1 >= k { (h >> (l - 1 - k)) & ((1 << k) - 1) } else { (h << (k - (l - 1))) & ((1 << k) - 1) };
        (((l as u64) << k) | mant) as usize
    };
    let ncell = 64usize << k;
    let mut cw = vec![0u64; ncell];
    let mut cwh = vec![0u128; ncell];
    let mut touched: Vec<usize> = Vec::new();
    let mut atoms: Vec<(u64, u64)> = vec![(ONE, ONE)];
    let mut tab: Vec<(u64, u64)> = Vec::new();
    for u in 0..nunits {
        let n = it.next().unwrap();
        tab.clear();
        for _ in 0..n {
            let h = it.next().unwrap();
            let w = it.next().unwrap();
            assert!(h <= ONE, "value above 1");
            tab.push((h, w));
        }
        for &(h, w) in &atoms {
            for &(th, tw) in &tab {
                let nw = ((w as u128 * tw as u128) >> E) as u64; // down
                if nw == 0 {
                    continue;
                }
                let nh = ((h as u128 * th as u128 + (ONE - 1) as u128) >> E) as u64; // up
                let c = cell(nh);
                if cw[c] == 0 {
                    touched.push(c);
                }
                cw[c] += nw;
                cwh[c] += nw as u128 * nh as u128;
            }
        }
        atoms.clear();
        for &c in &touched {
            let h = ((cwh[c] + cw[c] as u128 - 1) / cw[c] as u128) as u64; // mean, up
            atoms.push((h, cw[c]));
            cw[c] = 0;
            cwh[c] = 0;
        }
        touched.clear();
        if (u + 1) % 2000 == 0 {
            eprintln!("unit {} atoms {}", u + 1, atoms.len());
        }
    }
    let out = io::stdout();
    let mut o = BufWriter::new(out.lock());
    writeln!(o, "{} {}", nprimes, atoms.len()).unwrap();
    for (h, w) in atoms {
        writeln!(o, "{} {}", h, w).unwrap();
    }
}
