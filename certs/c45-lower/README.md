# Romanoff's constant: lower bound d ≥ 0.11140885 (tier 1, Selberg constant 8)

The lower density of A = {n odd : n = p + 2^k} satisfies

    d(A) ≥ 0.11140885

with Selberg's constant 8 and no unproved hypothesis. Two outward-rounded evaluations of the same final cells give
0.11140885461778269 (Rust engine) and 0.11140885461906316 (separately implemented Python evaluator). The stated value is the smaller one,
truncated.

The bound is the Tomar–Pintz second-moment bound on Eriksson's 71-prime modulus L_4S, computed with Eriksson's
method (see Credits). Changes include the following.
- all 1008 divisors g of the base period are tracked;
- for retained small-order parts, terms with one prime q of order > 1200 and q < 10^6 are assigned by divisor with an upper folding multiplier;
- the rest of the singular series is bounded at X = 10^10 (θ < 2.3852e-5, METHOD.md §5).

| lower bound, Selberg constant 8 | singular-series input | source |
|---|---|---|
| 0.107648 | own bounds for S(t), t \| 24 (Theorem 5, Table 1 of the 2014 preprint) | Elsholtz, Schlage-Puchta, Math. Z. 288 (2018); [2014 preprint](https://www.mathematik.uni-rostock.de/storages/uni-rostock/Alle_MNF/Mathematik/Struktur/Lehrstuehle/Algebra/papers/Rom6k.pdf) |
| 0.111362 | 1.936677367451 < R0 < 1.936832955 (certificate uses R0 < 1.936834) | L. Eriksson, [AIRR ARR-2026-67SVA6J4588YQS5T](https://airr.science/papers/ARR-2026-67SVA6J4588YQS5T/), [code](https://github.com/lluiseriksson/romanoff-lower-bound-c45) |
| **0.11140885** | the tail bound of METHOD.md §5 | this directory |

## Pintz's R0

**Our enclosure is 1.9366749103 < R0 < 1.9367786262.** Run `./verify.sh --r0` to check the
[lower endpoint](r0/README.md) independently of the final cells. It sums three disjoint subsets
of positive terms and checks the prime data against the supplied factorizations.

- Pintz [P2006, Lemma 2″], as cited by Eriksson, gave C₀R₀ < 1.2784421041, implying R₀ < 1.93656.
  Eriksson [E2026] disproved this estimate by proving R₀ > 1.936666046253.
  Here R₀ is the singular-series constant in Tomar's eq. (R0) over odd squarefree m with weight ∏ 1/(p − 2) and period ord_m 2.
- The proofs presented as unconditional by Tomar (hexagon:2611.00472) and Giraudin (hexagon:2611.00515) take
  R0 < 1.93656 as input. Johnston–Trudgian ([arXiv:2605.17825](https://arxiv.org/pdf/2605.17825#page=8)) quote it
  as their (17), citing Platt–Trudgian [28, p. 55].
- Elsholtz–Schlage-Puchta bound their own sums S(t) by factorization and a tail estimate ([preprint of 3 Sep 2014](https://www.mathematik.uni-rostock.de/storages/uni-rostock/Alle_MNF/Mathematik/Struktur/Lehrstuehle/Algebra/papers/Rom6k.pdf),
  Theorem 5 and Table 1); that text does not contain R0 or 1.93656. We did not check the Math. Z. version. [E2026] lists
  their 0.107648 among the bounds that rely on R0 < 1.93656. Johnston–Trudgian obtained 0.10788 by
  repeating their computation ([footnote 2](https://arxiv.org/pdf/2605.17825#page=3)).
- **Our upper bound for R0.** `romlow r0up - 10000000000 1200 3000000 1` (`r0up.json`) gives
  R0 < 1.9367786262. That is 5.43e-5 below Eriksson's upper endpoint. The parts, each rounded up, are:
  - α = 1.9363656499;
  - stop = 1.1479e-6;
  - β = 3.1174e-4;
  - γ = 4.3847e-5;
  - δ = 5.6250e-5;
  - total 1.9367786261650703.

  With Eriksson's lower endpoint, 1.936677367451 < R0 < 1.9367786262.

## Files

| file | what |
|---|---|
| `run.json` | engine input: group order, at most 32768 cells per merge, 128 cluster bins, the weights B_g^eff for all 1008 g, θ, C0 ≤ 0.660161816 |
| `bg.json` | `romlow l4s-bg 10000000000 1200 3000000 14 1000000` (14 threads): the weights B_g^eff and the four parts of θ, for m coprime to L_4S (`beta_exact` is a floating diagnostic sum of the retained class-(b) effective weights divided by their respective g, including the folding bound of METHOD.md §4) |
| `r0up.json` | `romlow r0up - 10000000000 1200 3000000 1`: the upper bound for R0 over all m |
| [`r0/`](r0/README.md) | prime table, factor lists, checks and outputs for the lower endpoint of R0 |
| `engine.json` | Selected fields of the Rust evaluation of `run.json` |
| `final.json`, release asset `final.bin.gz` | the 32768 final cells (mass, s lower/upper, V upper); `SHA256SUMS` has the hashes of the uncompressed `final.bin` and of `final.json` |
| `check_l4s.py` | the evaluator (Python, numpy and exact rationals), from the cells to d |
| `check_delta.py` | interval check (mpmath) of the analytic tail δ in `bg.json` and `r0up.json` |
| `EXPECTED_OUTPUT.txt` | Output of `check_l4s.py` on the published cells. |
| `engine/` | the Rust engine `romlow` with tails, r0c, r0up, l4s-bg, l4s-run and l4s-check |
| `checks/` | three small moduli of the same shape for brute force, and one with merges |
| `METHOD.md` | the argument, the tail lemmas, the rounding, the checks |

## Verify

```bash
./verify.sh --r0           # check the prime data and recompute the R0 lower endpoint (no final.bin needed)
gunzip final.bin.gz        # release asset, next to this README
./verify.sh                # the evaluator on the published cells (70-90 CPU-min, ~35 min on 6 cores)
./verify.sh --checks       # brute force vs engine on three small moduli; the evaluator on two of them
./verify.sh --rebuild      # rebuild the cells from run.json (its weights and θ) with the engine, then evaluate
```

Use Python 3.10+ with numpy for the cell evaluator and stable Rust for the engine. The `--checks` mode also needs mpmath.
The standalone `--r0` mode uses stable Rust and Python with `python-flint`. `bg.json` and `r0up.json` are rebuilt with
the two `romlow` commands above (l4s-bg about 20 min on 14 threads, r0up about 2 h on one core); these two computations run separately.

## Inputs and checks

We use the prime number theorem for a fixed modulus and the per-class sieve bound from
[Tomar §§2–4](https://hexagonmath.org/pdf/2611.00472v2) as external inputs. The code does not prove them.

**What the evaluator recomputes** (no code shared with the engine):
- the modulus: primality, orders of 2, the group and cluster coprimality conditions;
- P_lin and P_quad as exact rationals, and ln 2 from a series;
- the exact state distribution of the last slice group (9889 states over 7·13·73·19·37·109 residues);
- the 21 cluster distributions and their 128 bins, exact;
- the bound from the cells, every atom (cell × state × bin) with an outward error allowance; 200 random atoms are
  checked in exact rationals against their separately evaluated singleton bounds.

**What it takes on trust**, with the checks it runs on it:
- The cells come from the engine. The evaluator assumes they are mass-weighted bounds over a partition of the first
  nine groups' states: s lower and upper, and the collision tensors V upper, with the weights B_g^eff of `run.json`
  built in. It checks the following in exact rational arithmetic:
  - The stored masses are nonnegative and their exact sum differs from 1 by less than 10⁻¹². They are unused in the bound.
  - the slice sums bracket the exact E[∏|S_r|/n];
  - every one of the 90 column sums of V is at least its exact expectation, computed from the definitions and the
    weights.
- It does not rebuild the weights or the tail (`bg.json`, `r0up.json`). In `bg.json`, `r0up.total_up` leaves out the
  retained class-(b) terms with q < 10^6, which are in the weights; it is not an upper bound for the coprime mass, and only
  its parts β, γ, δ and stop enter θ. The upper bound for R0 is `r0up.json`.
- Rust checks the group permutation, selected order conditions and divisibility of each supplied g. It consumes
  the supplied weights, θ and C₀ without certifying their values. Python checks the divisor list, weight signs
  and finiteness, a threshold on the supplied C₀, and agreement of θ and C₀ with the metadata. The 90 column
  totals constrain aggregate moments. They cannot verify the assignment of the tensors to individual cells
  or the preceding merges. We use C₀ ≤ 0.660161816 as an external input (OEIS A005597, unchecked).

`verify.sh` checks that the weights in `run.json` match `bg.json` and that θ covers the exact sum of the four
stored binary64 parts. On published or rebuilt cells both evaluations must give at least 0.11140885.
Rebuilds use a temporary prefix and leave the published files in place.

With merges off on three small moduli, the engine was below brute force by 4.19e-15, 4.41e-15 and 5.20e-15 in a reference run.
These checks use synthetic weights. `--checks` requires a folding ratio ≤ 1 and an engine value at most
the brute-force value. On tiny and tiny_merged the separate evaluator must give at least the engine value.
Both comparisons allow an absolute gap of at most 1e-12 for floating-point rounding.

## Computation

Computations used a pool of 5 commodity machines (46 cores: macOS, Linux and Windows) coordinated by [superdupercomputer v0.1.1](https://github.com/fortunto2/superdupercomputer/releases/tag/v0.1.1), our open-source job pool for commodity machines (owner-aware scheduling, a known-answer check of each binary before its first job), and one rented 384-thread cloud CPU box, of which 96 threads computed the final cells. The published chain (R0 tail, weights, final cells, evaluator) took about 10 CPU-hours. The rental share was under $0.10.

## Credits

The following are Eriksson's [E2026] (AIRR ARR-2026-67SVA6J4588YQS5T, 11 Dec 2026):
- the modulus L_4S and the 4-slice factorization;
- the coprime-order folding with the weights B_g^eff;
- the Jensen-cell contraction (kd-tree, divisor-indexed collision tensors, cluster bins);
- the class decomposition of the singular series;
- the refutation of Pintz's R0 bound.

The indicator inequality is Pintz's, in Tomar's per-class second-moment form (hexagon:2611.00472).
The factor lists for orders up to 1200 in `r0/` are from D. Niedbala Giraudin (hexagon:2611.00515).

Ours:
- all 1008 g tracked;
- the retained class-(b) terms with q < 10^6 assigned by g with an upper folding multiplier;
- the tail at X = 10^10;
- the engine and the evaluator.

These were prepared with AI assistance under R. Salavatov's direction. The evaluator recomputes d from the
exported cells and supplied inputs. The results have not been verified line by line by a human expert.
