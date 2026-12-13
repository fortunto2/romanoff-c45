# Independent check of A. LaVerdi's C45 certificate (< 0.48935468)

Certificate: `cert_r8.json` from [alexanderlvdi/verified-results @ fbfaaf3b](https://github.com/alexanderlvdi/verified-results/tree/fbfaaf3b7cd3bfb419db6e7885b531a00d528b8b/23-romanoff-constant-c45),
sha256 `23a0494df7889f1dc5489b0f7811761959503c18a2ea07d10503ccc79d4bad26`. It uses the 35-prime base
histogram of this repository (`certs/c45-60/seed_histogram.txt.gz`, uncompressed sha256 `faeb3840…c046`).
Nothing here reuses his `verify_win.py` or `audit_verify.py`; his scripts were read, not run.

**Result: the certificate is valid.** Upper sum S ≤ **0.48935465445623648** (2^17 cells per octave),
below his own value 0.48935467412270293 and below the claim 0.48935468.

| file | what it does |
|---|---|
| `units.py` | own sieve and ord_q(2) for every added prime; checks the structure (orders, coprimality of moduli, duplicates, T0); builds the exact law of every unit (clusters with coupled primes, fractional units, mixed-order groups by a direct union of cosets) and checks its mass and mean |
| `romconv/` | Rust: product of the unit laws in fixed point 2^62, weights rounded down (lost mass charged 1/2), values rounded up, atoms of one logarithmic cell merged to their mean rounded up (Jensen) |
| `evalS.py` | exact rational sum over the base histogram, rounded up |
| `brute.py` | exact brute force of the averaging rules against the definition (Lemma 1 sum) on small configurations |

```bash
cargo build --release --manifest-path romconv/Cargo.toml
gunzip -c ../../certs/c45-60/seed_histogram.txt.gz > hist60.txt
python3 -I units.py cert_r8.json units.txt primes.txt            # 78 s
romconv 17 < units.txt > atoms17.txt                              # about 1 min (binary under target/release or $CARGO_TARGET_DIR)
python3 -I evalS.py hist60.txt atoms17.txt 0 primes.txt
python3 -I brute.py                                               # 1 s, needs numpy
```

| run | S (rounded up) |
|---|---|
| known answer: base + the 25 cluster primes of the 60-prime certificate | 0.48943934150034068 (published exact 0.48943934150033801) |
| cert_r8, 2^14 cells per octave | 0.48935467454078426 |
| cert_r8, 2^17 cells per octave | 0.48935465445623648 |
| cert_r8, 2^20 cells per octave | 0.48935465441300315 |

`brute.py`: the group laws equal a full enumeration of exponent tuples on 6 groups; on 5 configurations
(orders sharing factors with T0, coupled primes, mixed groups) and 6 values of λ the exact sum never
exceeds the averaged bound, with equal means.

Why the averaging is sound: with all other residues fixed, ν is linear in the survivors; averaging one unit's
residue (a fractional prime over its exponent class, a coupled prime over the part of its order prime to the
cluster modulus, a mixed group over the common translations t ∈ Z/D) replaces each [r killed] by its mean
(1/d, or |K|/D), and Jensen for min(C, ·) gives an upper bound, unit after unit. This is D. N. Giraudin's
Lemma 2 ([hexagon:2611.00570v1](https://hexagonmath.org/2611.00570v1)); for mixed groups translation
invariance is enough.
