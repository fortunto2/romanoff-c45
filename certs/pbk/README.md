# Upper and lower bounds for the density of p + b^k, b = 3, 5, 6, 7, 10

A_b = {p + b^k : p prime, k ≥ 0}. The accompanying note, *Upper and lower bounds for the density of the integers p+b^k for b=3,5,6,7,10*
(R. Salavatov, 2026), cites this release.

| b | lower density ≥ | Planitzer (2015), printed | upper density < | previous (LaVerdi 2026) |
|---|---|---|---|---|
| 3 | **0.07475736** | 0.073588 | **0.33321556** | 0.3332490 |
| 5 | **0.08183368** | 0.081702 | **0.37274159** | 0.3735175 |
| 6 | **0.05775533** | 0.057118 | **0.26225350** | 0.2624690 |
| 7 | **0.06132869** | 0.060297 | **0.28465771** | 0.2847725 |
| 10 | 0.05615393 | **0.056825** | **0.25691972** | 0.2570565 |

For b = 10 the value printed by Planitzer is higher than ours, and we claim no improvement there.

`lower/planitzer_replay.py` evaluates the printed sums on both the original modulus g^m − 1 and its odd
squarefree part. Prime powers repeat the same surviving patterns. For odd g only half the lifts survive
parity, and their two moment terms both double. The replay checks exact normalized counts of all nonempty
patterns and compares both evaluations. With the thesis constant 0.6601, truncating the singleton shortcut
to six places reproduces Table 5.1. This does not establish how the table was printed. The full pair term
is also evaluated with the note’s upper bound 0.66016181584686958. These are numerical comparisons only.

Sources include S. Planitzer, *On integers of the form p+g^n*,
master's thesis, TU Graz 2015, doi:10.3217/kydpy-6rg98, Table 5.1; A. LaVerdi,
[verified-results/29-generalized-romanoff-multi-base](https://github.com/alexanderlvdi/verified-results/tree/fbfaaf3b7cd3bfb419db6e7885b531a00d528b8b/29-generalized-romanoff-multi-base)
@ fbfaaf3b.

## Upper bounds (`upper/`)

d̄(A_b) ≤ E_a min(c_b, κ ν(a)) with c_b = ∏_{q | b(b−1)} (1 − 1/q), κ = (1/(T log b)) ∏ q/(q−1), the base-2
method of this repository with ord_q 2 replaced by ord_q b.

- `certs/b<b>/`: `base.txt` (base primes), `dp_args.txt` (the `../../dp_seed2.cpp` call that produced
  `seed_histogram.txt.gz`), `units.cfg`, `primes.txt.gz` (unit primes), `eval.txt` (S rounded up at 40 digits),
  `SHA256SUMS` (histogram, units, atoms, primes).
- `upb.py units` builds the units (single primes, prime-order clusters, groups of three of order ≤ 200) with the
  tables of `../../checks/laverdi-r8/units.py`; `romconv` (same directory) convolves them; `upb.py eval` evaluates
  against the histogram in exact rationals. `test_upb.py`: brute-force checks for b = 2, 3, 5, 6, 7, 10.
- `../../dp_seed2.cpp` takes `--base b` (default 2). Its self-test covers all six bases.

A separate Rust implementation (a port of the same dynamic program) reproduced all five histograms byte for byte. That program
(`upper.rs`) and the original base-2 lower-bound driver used for comparison are outside this release.
Every verification mode checks the following SHA-256 digests of the **decompressed**
`upper/certs/b<b>/seed_histogram.txt.gz` files, even when `UPPER_BASES` selects a subset.

```text
b3  41f34629e589a3920d8736cbc15cbe1118f00d7b2d105eb789969ff8fdc351c0
b5  cdfdc6d0b161ac5baccfb17d10bd6788c9b807762ce53663c84f159ee2458ca0
b6  89612cc32d2203bfb2777d9366cdb0f99d3dd2925fbce5aa057298578fbf0174
b7  9cacfcea4f25bee0b1facc1d65f0d9d41c362305f6a62416ca40d90452b5972e
b10 787ba0609edbb47f600fcf295f255bb29c589ee45df6a4b637f5c7b59249578e
```

## Lower bounds (`lower/`)

The second-moment bound of Pintz and Elsholtz–Schlage-Puchta in Tomar's form, base b: log 2 → log b, ord_q 2 → ord_q b,
the constant factor F_b = ∏_{odd p | b} (p−1)/(p−2) in the singular series, and a rigorous upper bound for
R_0(b) = Σ_{m odd squarefree, (m,b)=1} f(m)/ord_m b (Eriksson's decomposition; the large-prime count uses
Φ_t(b) ≤ (b+1)^φ(t)).

- `runs/b<b>.json` (`b3p`, `b10p`: reduced moduli for comparison): modulus l, period, R_0(b) bound used, θ, and `bound_exact` (exact fraction).
- `r0/r0b<b>.json`: `romlow r0up - 30000000 300 3000000 2 <b>` (all classes; `total_up` is the bound).
- `engine/`: the Rust crate (`romlow check | tails | enum | r0up`); `lowb.py` drives it, `bound.py` holds the shared
  constants. `check_delta_rational.py` checks the prime product, the grid, all three tail components and
  the total with rational bounds. `check_delta.py` provides a secondary mpmath.iv check.

## Reproduce

```
./verify.sh          # Re-evaluate all five upper bounds using the stored histograms.
./verify.sh --r0     # Also rebuild all six R0(b) files and compare every field.
./verify.sh --full   # Also regenerate all five histograms and compare them byte for byte.
```

Run these commands from `certs/pbk` with `PYTHONOPTIMIZE` unset. Every mode checks the hashes and published
decimals, rebuilds all seven lower runs, compares every field except elapsed time and the prime file path,
and checks all six analytic R0 tails, the Planitzer replay, and all five histogram inputs and moment identities.
Each upper evaluation regenerates the units, primes and convolution and compares the result with the stored sum.
Only `--full` regenerates the production histograms. The default uses the stored R0 files.

For a partial check, `UPPER_BASES=6 ./verify.sh` limits upper re-evaluation to base 6. A space-separated
subset also works with `--r0`, which still rebuilds all six R0 files. `--full` requires all five upper bases.

All modes need Python >= 3.10 (sympy, numpy, mpmath), Rust >= 1.86 with Cargo (the lower engine declares it as `rust-version`) and g++ with C++17. Each compiles `../../dp_seed2.cpp`
and runs its `--self-test` and the small brute-force upper checks for all six bases. To run the latter
separately, put the built `../../checks/laverdi-r8/romconv/target/release` directory on `PATH` and pass
the compiled histogram program as the sole argument to `python3 upper/test_upb.py /path/to/dp_seed2`.

The production histograms took a fraction of a second to 12 minutes on 8 to 12 threads. Each lower bound takes seconds.

Credits: method and certificates build on A. LaVerdi, D. N. Giraudin, T. S. Tomar, L. Eriksson, S. Planitzer,
C. Elsholtz and J.-C. Schlage-Puchta, J. Pintz.
