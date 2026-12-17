# Romanoff's constant (C₄₅) — upper density < 0.4892527 and lower density ≥ 0.11140885

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24796676.svg)](https://doi.org/10.5281/zenodo.24796676)

All our results and verifications, one verify script each: https://github.com/fortunto2/discovery-lab-results

**Latest: C₄₅ < 0.4892527** ([certs/c45-phase](certs/c45-phase), v1.6.0): the phase corrections of Tiruviluamala and Wright on our c45-51-profile surrogate, with a tighter per-bin enclosure of the Jensen gap. Previous: C₄₅ < 0.48926165 ([certs/c45-51-profile](certs/c45-51-profile)).

**Other bases.** We count all integers p + b^k (p prime, k ≥ 0) among all positive integers.
The [v1.5.0 certificates](certs/pbk-v2) give upper densities strictly below
0.33318800, 0.37249070, 0.26222067, 0.28460728 and 0.25680440 for b = 3, 5, 6, 7 and 10, respectively.
The [original certificates](certs/pbk) (v1.4.0) give the unchanged lower bounds.
These exceed Planitzer's printed values for b = 3, 5, 6 and 7. For b = 10 his printed value is higher.
`dp_seed2.cpp` accepts `--base b` and its base-2 output is unchanged.

**Lower bound: d(A) ≥ 0.11140885** ([certs/c45-lower](certs/c45-lower), release v1.3.0) on L. Eriksson's 71-prime modulus L_4S, with his method. Includes final cells, Rust engine, separate Python evaluator and checks.

A certificate for an upper bound on [Romanoff's constant](https://teorth.github.io/optimizationproblems/constants/45a.html)
(C₄₅ in Tao's optimization-constants repository): the upper density of

    A = {n odd : n = p + 2^k, p prime, k ≥ 0}

satisfies **d̄(A) < 0.489439341500339** (60 primes). The certified rational sum is
S = 0.48943934150033801424898548473662841367116705104822… (numerator and denominator in
`certs/c45-60/summary.json`).

| bound | source |
|---|---|
| 0.490249407811155 | Griego, 36 primes |
| 0.490180063290061 | Yoo, 38 primes |
| 0.489596115074071 | Patankar, [#281](https://github.com/teorth/optimizationproblems/pull/281), 21-prime base |
| 0.489520050199154 | this repository, 51 primes (`cert-51.json`) |
| 0.489507858991149 | this repository, 52 primes (`cert-52.json`) |
| 0.489481743486002 | this repository, 54 primes (`cert.json`) |
| 0.489473818147233 | Patankar, 57 primes, built on the 54-prime set |
| 0.489440909905826 | Patankar, 59 primes |
| **0.489439341500339** | this repository, 60 primes (`cert-60.json`): Patankar's 59 + **2731** |
| 0.489356157186869 | D. N. Giraudin, [hexagon:2611.00570v1](https://hexagonmath.org/2611.00570v1): averaging lemma, all odd primes < 200 000 added to Patankar's 59-prime certificate |
| 0.489355130049283 | InfinitySpeed, [#1](https://github.com/fortunto2/romanoff-c45/issues/1): Giraudin's lemma on this repository's 35-prime histogram, all odd primes < 10⁶ ([code](https://github.com/InfinitySpeed/mathematical-results-2026-12-06/tree/cdfbb47227a2d7391900378d2e9a9f3fc0e83513/romanoff-density)); independently checked here |
| 0.48935468 | A. LaVerdi, [LaV2026](https://github.com/alexanderlvdi/verified-results/tree/fbfaaf3b7cd3bfb419db6e7885b531a00d528b8b/23-romanoff-constant-c45) (in Tao's table since 7 Dec 2026): this repository's 35-prime histogram, 21,270 primes, translation-orbit joint Jensen averaging for mixed-order groups; independently checked here ([checks/laverdi-r8](checks/laverdi-r8), S ≤ 0.48935465445623648) |
| 0.48926165 | this repository, [certs/c45-51-profile](certs/c45-51-profile): we average 400 units from the augmented LaVerdi construction against the exact profile of the 51-prime base modulo 4 (S ≤ 0.489261643730) |
| 0.489260965 | D. Wright, [NW2026-45a](https://github.com/d3lefts/d3lefts/tree/2c10cea5223bed07558be949e71786132634d935/research/optimization-constants/2026-12-16/45a): conditional mod-8 refinement of the c45-51-profile surrogate; Tao 45a |
| 0.4892559 | N. Tiruviluamala, [romanoff-c45a-mod48](https://github.com/theslyprofessor/romanoff-c45a-mod48/tree/3b2855faa900a8fd67a4d424e6ec7018dc132981) (#990): phase of 331 mod 12 and 673 mod 48 on the c45-51-profile surrogate; its claim confirmed here with our own code (different enclosure, [certs/c45-phase](certs/c45-phase)) |
| 0.489253455114 | D. Wright, [#996](https://github.com/teorth/optimizationproblems/pull/996): adds the joint event (331 and 673 both active) |
| **0.4892527** | this repository, [certs/c45-phase](certs/c45-phase): the same three events with a tighter per-bin enclosure of the Jensen gap (C₄₅ ≤ 0.489252652370) |

The rows by other authors are marked by name. The 0.48926165 row keeps each unit's shift exact mod gcd(D, 4) against the base survivors' law by r mod 4 and averages only the rest (method, certificate and checks in `certs/c45-51-profile`, code in `profile/`). Giraudin's averaging lemma lets primes of any order of 2
outside the base enter the bound; InfinitySpeed applied it to the 35-prime base histogram of the 60-prime certificate
(sha256 `faeb3840…c046`). We reproduced their value from their generator, and also with a separate
implementation (own sieve, orders, units and grid, exact rational final sum), which gives
S = 0.48935511642713151… < 0.489355130049283.

The 54-prime bound is in [Tao's table](https://teorth.github.io/optimizationproblems/constants/45a.html) as [S2026] since 1 Dec 2026 (PR #290, merged through #480). How it was found: https://rustman.org/wiki/math-autoresearch-competitions/

<!-- related-works:start -->
## Related works

- Formally verified in Lean 4: [romanoff-profile-lean v1.1.1](https://github.com/fortunto2/romanoff-profile-lean/tree/v1.1.1), [doi:10.5281/zenodo.25238124](https://doi.org/10.5281/zenodo.25238124), Palomar submission pending — the single-prime reduction and the 0.4925 example. The 0.48926165 evaluation is outside the proof. [v1.1.0 archive](https://doi.org/10.5281/zenodo.25238125)
- Formally verified in Lean 4: [pbk-profile-lean v1.0.1](https://github.com/fortunto2/pbk-profile-lean/tree/v1.0.1), [doi:10.5281/zenodo.25238122](https://doi.org/10.5281/zenodo.25238122), Palomar submission pending — the finite part of Theorem 1, Theorem 2 and Lemma 3 for general bases. Numerical density bounds are outside the proof. [v1.0.0 archive](https://doi.org/10.5281/zenodo.25238123)
- Romanoff upper density below 0.489481743486002 (v1.0.0) (release) — [GitHub](https://github.com/fortunto2/romanoff-c45/releases/tag/v1.0.0)
- Romanoff upper bound with 60 primes (v1.1.0) (release) — [DOI 10.5281/zenodo.24860395](https://doi.org/10.5281/zenodo.24860395) · [GitHub](https://github.com/fortunto2/romanoff-c45/releases/tag/v1.1.0)
- Romanoff upper density below 0.48926165 (v1.2.0) (release) — [DOI 10.5281/zenodo.25157165](https://doi.org/10.5281/zenodo.25157165) · [GitHub](https://github.com/fortunto2/romanoff-c45/releases/tag/v1.2.0)
- Romanoff lower density at least 0.11140885 and enclosure of R₀ (v1.3.0) (release) — [GitHub](https://github.com/fortunto2/romanoff-c45/releases/tag/v1.3.0)
- 45a, lower side: replay of Tomar's and Giraudin's lower bounds for Romanoff's constant (verification) — [GitHub](https://github.com/fortunto2/discovery-lab-results/tree/main/results/45a-lower-verify-tomar-giraudin)
- Romanoff’s constant and general-base density certificates (software) — [DOI 10.5281/zenodo.24796676](https://doi.org/10.5281/zenodo.24796676) · [GitHub](https://github.com/fortunto2/romanoff-c45)
- SuperDuperComputer: a job pool for exact search on the computers a family already owns (tool) — [DOI 10.5281/zenodo.25141248](https://doi.org/10.5281/zenodo.25141248) · [GitHub](https://github.com/fortunto2/superdupercomputer)
- 45a: Romanoff's constant, upper bound C₄₅ < 0.48926165 (verification) — [GitHub](https://github.com/fortunto2/discovery-lab-results/tree/main/results/45a-romanoff-upper)
- Upper and lower bounds for the density of the integers p+b^k for b=3,5,6,7,10 (note) — [DOI 10.5281/zenodo.25206022](https://doi.org/10.5281/zenodo.25206022)
- Densities of primes plus sparse sequences: a survey of bounds and their computational evidence (paper) — [DOI 10.5281/zenodo.25238236](https://doi.org/10.5281/zenodo.25238236) · [Hexagon 2612.02376](https://hexagonmath.org/abs/2612.02376)
- 45a · Romanoff survey arithmetic (verification) — [GitHub](https://github.com/fortunto2/discovery-lab-results/tree/45a-romanoff-survey-v1/results/45a-romanoff-survey)
- 45a: Romanoff's constant, upper density of odd p + 2ᵏ in Lean (verification) — [GitHub](https://github.com/fortunto2/discovery-lab-results/tree/main/results/45a-romanoff-profile-lean)
- Discovery Lab: verified results (tool) — [GitHub](https://github.com/fortunto2/discovery-lab-results)
- Six independent replays of recent machine-assisted bounds: Erdős #757, diagonal Ramsey and Romanoff’s constant (note) — [DOI 10.5281/zenodo.25156945](https://doi.org/10.5281/zenodo.25156945)
- 45a: independent verification of A. LaVerdi's C₄₅ < 0.48935468 (verification) — [GitHub](https://github.com/fortunto2/discovery-lab-results/tree/main/results/45a-verify-laverdi)
- 45a: independent verification of InfinitySpeed's C₄₅ < 0.489355130049283 (verification) — [GitHub](https://github.com/fortunto2/discovery-lab-results/tree/main/results/45a-verify-infinityspeed)
- Romanoff's constant C45: new bounds and a false estimate (video) — [YouTube](https://www.youtube.com/watch?v=W39G-GkPUgY)
- Two-sided density certificates for five bases (v1.4.0) (release) — [DOI 10.5281/zenodo.25184684](https://doi.org/10.5281/zenodo.25184684) · [GitHub](https://github.com/fortunto2/romanoff-c45/releases/tag/v1.4.0)
- Profile replay for the five general-base upper bounds (v1.5.0) (release) — [GitHub](https://github.com/fortunto2/romanoff-c45/releases/tag/v1.5.0)
- 45a: Density bounds for p + bᵏ with b = 3, 5, 6, 7, 10 (verification) — [GitHub](https://github.com/fortunto2/discovery-lab-results/tree/main/results/45a-pbk-bounds)
- Romanoff's constant: new upper and lower bounds and a rigorous enclosure of R_0 (paper) — [DOI 10.5281/zenodo.25206004](https://doi.org/10.5281/zenodo.25206004) · [Hexagon 2612.02030](https://hexagonmath.org/abs/2612.02030)
<!-- related-works:end -->

## Citations

- R. Salavatov, *Romanoff's constant: new upper and lower bounds and a rigorous enclosure of R₀*, [doi:10.5281/zenodo.25206004](https://doi.org/10.5281/zenodo.25206004), also [hexagon:2612.02030](https://hexagonmath.org/2612.02030).
- R. Salavatov, *Upper and lower bounds for the density of the integers p + b^k for b = 3, 5, 6, 7, 10*, version 2, [doi:10.5281/zenodo.25206022](https://doi.org/10.5281/zenodo.25206022).
- Software and certificates, all versions of romanoff-c45, [doi:10.5281/zenodo.24796676](https://doi.org/10.5281/zenodo.24796676).

## The 60-prime set

V. Patankar's 59-prime set ([P2026c](https://github.com/vidigoat/optimization-records/tree/eff83aa564d9cc74e98d6fbae308b877ad692a4a/tao/certificates/c45/v3): the 54 primes below plus 953, 1613, 2113, 331, 673) and the base prime **2731** (order 26: 2¹³ + 1 = 3 · 2731), which divides T₀ = 12252240, so T₀ and the group structure are unchanged; 2731 joins the group {8191, 53, 157, 1613} (L = 52). Base 35 primes, clusters as for 54 (25 primes). Gain over 59 primes: 1.568e-6.

- Histogram: exact counts for ν₀ ≤ 1,528,068 (1,500,762 entries) and one aggregate line for the classes above, sha256 of the uncompressed text `faeb38402213e6d89d06a3fbc962f2192c0498075571697ab6530becd37fc046`.
- Computed with the generator below in parts mode (`--parts DIR --part-chunk 10`: 22,073 chunk files of partial histograms, 1.16e14 (σ, β) pairs, 9.5 h on 128 threads), summed by `fold_parts.py` (exact 256-bit sums in 32-bit limbs, total checked to equal M₀ = ∏ base primes), and checked by `verify_cert.py` twice: on the generating machine and again on another from the downloaded `.gz` (`EXPECTED_OUTPUT-60.txt`).
- Rebuild: `./dp_seed2 --threads N --parts parts --part-chunk 10 $(dp_args of cert-60.json) > /dev/null`, then `python3 fold_parts.py parts acc && python3 fold_parts.py parts acc --emit 1528068 M0 > seed_histogram.txt` (needs numpy; M0 = product of the base primes), then `python3 verify_cert.py cert-60.json seed_histogram.txt --self-test`.

## Verify

```bash
./verify.sh --stored        # check the stored histograms, 60 primes included (about 40 s)
./verify.sh cert-51.json    # rebuild the 51-prime histogram from the residue conditions, then check (~17 min)
./verify.sh                 # rebuild the 54-prime histogram, then check (~1 h with THREADS=2, ~4 GB)
```

A C++20 compiler and Python 3.10+ (standard library only). `EXPECTED_OUTPUT*.txt` are the verifier's outputs.
The rebuilt histograms must hash to (sha256 of the uncompressed text):

- 60 primes: 1,500,762 bins + 1 aggregate line, `faeb38402213e6d89d06a3fbc962f2192c0498075571697ab6530becd37fc046`
- 54 primes: 1,434,945 bins + 1 aggregate line, `e011429b8f49cd362db1f8a3273fe5ceeff97d1067af1e97bfbbdf2bddfaf91c`
- 52 primes: 592,715 entries, `3c89e3e0a5409e63ab73766a1dbdfbd5aca143a6d31145465797af2632f0dff9`
- 51 primes: 56,798 entries, `67943dd51e6df1e671741f8ad72b22283899a8c976d93cd9549472a003857b6f`

## The inequality

For a finite set P of odd primes, M = ∏P, T = lcm ord_q(2) (Erdős' obstruction argument, as used by
Habsieger–Roblot, Chen–Dai–Li, Griego, Yoo):

    d̄(A) ≤ Σ_{a mod M} min( 1/(2M), ν(a) / (T φ(M) log 2) ),   ν(a) = #{r mod T : gcd(a − 2^r, M) = 1}.

P is split into a *base* (exact histogram of ν₀ over a mod M₀) and *clusters* (primes of one odd order,
coprime to the base period and to each other, so ν = ν₀ · ∏ h_d by CRT). log 2 is replaced by the rational
lower bound 2 Σ_{j<40} 1/((2j+1) 3^(2j+1)), which only increases the sum.

## The set (54 primes)

Base, 29 primes, orders dividing T₀ = 12252240 = 2⁴·3²·5·7·11·13·17:

- 3, 5, 7, 11, 13, 17, 19, 29, 31, 37, 41, 61, 73, 257 (Yoo's base)
- 43, 127, 241, 113, 109, 97, 151 (added in #281)
- **8191, 53, 157** (orders 13, 52, 52), **23, 89, 397, 683** (orders 11, 11, 44, 22) and **137** (order 68), new here

Clusters, 25 primes: 23: 47, 178481 | 29: 233, 1103, 2089 | 37: 223 | 43: 431, 9719 | 47: 2351, 4513 |
53: 6361 | 73: 439 | 79: 2687 | 83: 167 | 113: 3391 | 131: 263 | 179: 359, 1433 | 191: 383 | 233: 1399 |
239: 479, 1913, 5737, 176383 | 251: 503 (Griego's and Yoo's clusters, without orders 11 and 13).

Why the new primes were missed: 8191 (order 13) and 23, 89 (order 11) sat in clusters, which keeps 13 and 11
out of the base period. Moving them into the base leaves the sum unchanged (same CRT factorisation) and makes
primes of order 2p and 4p available. Measured gains: {53, 157} 7.61e-5, 397 1.22e-5, {683, 137} 2.61e-5.

The 51- and 52-prime certificates are subsets: without 23, 89, 397, 683, 137 in the base, and without 683, 137.

## How the base histogram is computed

Grouping the base primes by the part of their order outside 12 (2-part beyond 4, 3-part beyond 3, each prime
≥ 5) splits r mod T₀ into r mod 12 and one private coordinate per group, and a prime only constrains r mod 12
and its group's coordinate. Hence

    ν₀ = Σ_{c mod 12} ∏_G α_G(c),   α_G(c) = #{x mod 12·P_G : x ≡ c (12), x admissible for G},

with independent α_G. Each group's law is an exact DP; partial products are merged up to the affine maps of
Z/12. Groups whose orders are prime to 3 see only r mod 4: with σ_s = Σ_{c ≡ s (4)} of the product of the other
groups, ν₀ = Σ_{s mod 4} σ_s β_s, where σ ranges over its orbits under the affine maps of Z/4 and β over every
element of the law of the other groups. Counts are 256-bit (M₀ ≈ 10⁵²).

For the 54-prime certificate the pairs (σ, β) are summed per weight of β, and a pair is not enumerated when
its ν₀ is certainly above C = 1,538,836 (the entry sum of σ times the least entry of β already exceeds C).
Those classes go to one aggregate line `# above C count Σν₀ Σν₀²`, computed exactly from suffix sums. For
ν₀ > C the term is 1/(2M) for every cluster multiplier, which the verifier checks ((C+1)·m_min ≥ thr), so the
aggregate changes nothing in S. On the 51- and 52-prime sets this path gives histograms byte-identical to the
plain one without the cut, and with the cut the same bins up to C and the same count, Σν₀, Σν₀² above it.
`dp_seed2.cpp --self-test` checks every mode against direct enumeration over a mod M₀ on small prime sets.

`verify_cert.py` does not trust the generator: it checks the histogram's total (= M₀) and its first two moments,
aggregate included, against values computed directly from the residue conditions, checks its own pipeline
against the bound computed from its definition on a small prime set (and that a cut below the trivial regime is
rejected), and evaluates S with `Fraction`s.

## Cross-checks

- Griego's and Yoo's seed histograms are reproduced byte for byte, and their sums to all 100 printed digits.
- The 21-prime base histogram of #281 is reproduced byte for byte (sha256 `238174d0…fcc41d`) by two different
  modes of the generator; this is an independent replay of that result.
- The 51-prime histogram was rebuilt from this package in a clean copy and matches.

## Credits

The inequality and the base/cluster certificate format are Sebastian Griego's
([c45-romanoff-certificate](https://github.com/sebastian-griego/c45-romanoff-certificate)); Andrew Yoo improved
the prime set ([romanoff v3](https://github.com/andrew-yoo/romanoff/tree/v3)); V. Patankar's
[#281](https://github.com/teorth/optimizationproblems/pull/281) extended the base to 21 primes, which this base
contains, and his 59-prime set (P2026c) is the 60-prime set without 2731. The generator and verifier here were written independently of theirs.
D. N. Giraudin's averaging lemma ([hexagon:2611.00570v1](https://hexagonmath.org/2611.00570v1)) and InfinitySpeed's
computation on the 35-prime histogram ([#1](https://github.com/fortunto2/romanoff-c45/issues/1)) give the bounds
0.489356157186869 and 0.489355130049283; A. LaVerdi's certificate on the same histogram gives 0.48935468.

Found and prepared with Claude (Anthropic) agents under Rustam Salavatov's direction (search, generator,
verifier and text). The value is recomputed by the code in this repository; it has not been verified line by
line by a human expert.

MIT license.
