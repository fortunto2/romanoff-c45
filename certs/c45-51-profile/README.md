# C₄₅ < 0.48926165: averaged units with the exact base profile mod 4

**Result.** d̄({p + 2^k}) ≤ S = **0.489261643730** (rounded up; exact value of the certified parts
141020067608644857 / 2^58 = 0.48926164372910…), which is 9.30e-5 below [LaV2026] (0.48935468).

## Construction

- **Base:** the 51-prime certificate of this repository (`cert-51.json`: 24-prime DP base, T₀ = 65520, plus 27 cluster
  primes; histogram `certs/c45-51/seed_histogram.txt`).
- **Added units:** the units of A. LaVerdi's `cert_r8.json` ([LaV2026] @ fbfaaf3b, sha256 `23a0494d…ad26`): clusters,
  coupled primes, fractional units, mixed-order translation-orbit groups. On top of those, the c45-51 cluster ℓ = 11 {23, 89},
  and his 9 base primes outside our 51 as fractional units. That makes 17,792 units with 21,246 added primes (`profile/units51.py`).
- **What changes.** Giraudin's Lemma 2 (and [LaV2026] after it) averages each unit over its free shift by Jensen,
  against the survivor count ν₀ of the base class. For a unit of order D with g = gcd(D, 4) > 1, the shift t is kept
  exact mod g and only its lift is averaged. A survivor r ≡ s (mod 4) is then killed with probability
  (g/D)·|K ∩ (s − c + gZ)|, where c = t mod g. So ν = Σₛ Pₛ Vₛ, with Pₛ the base survivors in class s mod 4 and Vₛ the
  product of the unit factors. Averaging c afterwards gives back Lemma 2 exactly, so this never loses. It gains
  because P is far from uniform: the base primes 3 and 5 put on average about 0.64 of a class's survivors into one
  residue mod 4, and Jensen over the whole shift throws that away.
- **Survivor law by r mod 4.** Pₛ = σₛ·βₛ is exact for the 24-prime base. The B-side law σ (17 primes) comes from the
  generator's `--sigma-cache` (sha256 `54344ed7…a155`) and the A-side law β is enumerated on Z/4 (`alaw.txt`). Pairing
  them reproduces `certs/c45-51/seed_histogram.txt` exactly (all 56,798 bins, mod 2^128). The joint law is
  stored as 1,088,673 cells (`pcells`: 12 bits of log ν, shares on a 1/8 grid, every cell replaced by its weighted mean).
- **Units used exactly:** the 400 units with the largest mod-4 contrast (`vec_400.txt`). The rest go in as
  Jensen atoms (`atoms_rest400_17.txt.gz`, `romconv` with 2^17 cells per octave, as in `checks/laverdi-r8`).
  `vecJ_400.txt` holds the same 400 units with their Jensen (scalar) tables, for the comparison.

## Why S is an upper bound

The integrand min(1/2, κ·ν·H) is concave in P, in V and in y = ⟨P, V⟩. Every merge in `profconv`
(cells, joint states) replaces atoms by their weighted mean, so it can only raise S. Every float operation is
rounded outward: masses down; survivor values, h and κ up. The evaluator returns two parts, and
S = 1/2 − A/2 + B is formed exactly from them, with any missing mass counted at 1/2.

## Numbers (this certificate)

| N exact units | Jensen, same units | exact profile |
|---|---|---|
| 0 (control) | 0.48941867300938 (exact 51-prime value with these units: 0.489418673008005) | n/a |
| 50 | 0.489418675769 | 0.489270474693 |
| 200 | 0.489418684636 | 0.489262881121 |
| **400** | 0.489418692664 | **0.489261643730** |

All runs carry the full cell mass (0.999999999998837 after rounding down). `result.json` holds the exact parts and sha256s.

## Verify

```bash
cargo build --release --manifest-path profile/profconv/Cargo.toml    # no dependencies
profconv check                                                       # known answer 6.4/17 (from above, < 1e-14)
# P cells: release asset c45-51-profile-pcells.bin, sha256 022fa527dc14e170cf1e1148496ca150962797d0390f0ac7608ad5b02bf7d224
gunzip -k certs/c45-51-profile/atoms_rest400_17.txt.gz
cd certs/c45-51-profile
profconv job pcells.bin 0 1088673 vec_400.txt atoms_rest400_17.txt "$(head -1 kappa.txt)" 12 8 > parts.json   # ~1 h, one core
python3 -c "import json;from fractions import Fraction as F;d=json.load(open('parts.json'));print(float(F(1,2)-F(d['a'])/2+F(d['b'])))"
```

The exact sum of the parts is 141020067608644857/2^58.

2026-12-14: the `profconv job` line read `kappa.txt` where profconv expects the number itself; it is now
`"$(head -1 kappa.txt)"`. The certificate and its value are unchanged. Replacing `vec_400.txt` with `vecJ_400.txt` gives the Jensen value.

**Rebuild the inputs** (optional):

```bash
python3 -I profile/units51.py cert_r8.json out 400       # vec_400, vecJ_400, rest_400, alaw, kappa (needs numpy)
romconv 17 < out/rest_400.txt > out/atoms_rest400_17.txt  # checks/laverdi-r8/romconv
./dp_seed2 --threads 8 --sigma-cache sigma-B21.bin --fuse 2 \
  --hier2 3 7 5 13 / 37 109 19 73 / 31 11 41 61 151 / 17 257 97 241 '|' 29 > /dev/null
profconv phist sigma-B21.bin alaw.txt certs/c45-51/seed_histogram.txt 12 8 8 pcells.bin
```

`phist` stops unless the paired ν histogram equals the seed histogram mod 2^128. Cell means are float sums, so a
rebuilt `pcells.bin` can differ from the released one in the last bits, depending on summation order. Every
version is an upper bound by the argument above.

## Checks of the method

- `profile/brute_profile.py`: brute force of the lemma over every class and every joint unit shift, in exact
  rationals. It covers 11 small configurations at several scales (60 cases), including orders sharing 3 and 4 with T₀,
  fractional g = 2 and g = 4 units and mixed groups. In every case exact ≤ profile ≤ Jensen.
- `profile/e2e_small.py PROFCONV DP_SEED2 WORKDIR`: end to end on a small base (B {3,5}/{7,13}, A {29}, T₀ = 84). It
  runs generator → σ → `phist` → units → `job` and compares against direct enumeration. Exact ≤ profile ≤ Jensen at 4 scales;
  the seed histogram matches.
- `profile/test_pipeline.py PROFCONV WORKDIR`: the evaluator against an exact Fraction model. It agrees to 1.4e-13, from above.
- `profile/eval_exact.py`: the N = 0 baseline in exact rationals (0.489418673008004606).
- An independent Monte Carlo, written without the evaluator or the merges, gives the N = 50 gain as 1.37e-4 ± 0.09e-4 (ours 1.48e-4).

[LaV2026]: https://github.com/alexanderlvdi/verified-results/tree/fbfaaf3b7cd3bfb419db6e7885b531a00d528b8b/23-romanoff-constant-c45
