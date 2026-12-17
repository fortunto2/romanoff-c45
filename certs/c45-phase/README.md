# C₄₅ < 0.4892527: tighter bin enclosure for the phase-corrected surrogate

**Claim.** C₄₅ ≤ 57811966916019030028260781686030578237747017040031120541891 / 118163829334541077700024139005157455304052247541114191478784
= 0.489252652369143525… < 0.4892527 (grid G = 131,072; exact rationals).

**What it builds on.**
- [S2026c] this repository, [certs/c45-51-profile](../c45-51-profile) (v1.2.0): the surrogate
  S = 141020067608644857/2⁵⁸ = 0.489261643729…, reproduced exactly from its `result.json`.
- [Tir2026-45a] N. Tiruviluamala ([romanoff-c45a-mod48 @ 3b2855f](https://github.com/theslyprofessor/romanoff-c45a-mod48/tree/3b2855faa900a8fd67a4d424e6ec7018dc132981)):
  on the event of probability 4/15 where 3 and 5 leave one class mod 4, keep the phase of 331 mod 12 and of 673 mod 48
  before Jensen averaging (two disjoint single-active events).
- [NW2026-45ab] D. Wright ([teorth/optimizationproblems#996](https://github.com/teorth/optimizationproblems/pull/996)):
  the joint event where 331 and 673 are both active, with conditional probability (15/331)(12/673) given the 4/15 event.

**What is new here.** Only the enclosure of the Jensen gap on each logarithmic bin. Writing min(1/2, y) = (1 + 2y − |1 − 2y|)/4,
the linear terms cancel exactly; the fine |·| term is bounded below with one sign chosen per bin and the coarse one above
by Cauchy–Schwarz, instead of taking the minimum of the gap at the bin's endpoints. Same events, same weights, same inputs.

| Run | Reduction ≥ | C₄₅ ≤ |
|---|---:|---:|
| G = 32,768, single-active events only (`--no-joint`) | 8.698002531e-6 | 0.489252945727 |
| G = 32,768, with the joint event | 8.985691431e-6 | 0.489252658038 |
| G = 131,072, with the joint event | 8.991359961e-6 | 0.489252652370 |

The `--no-joint` line confirms the bound claimed in [Tir2026-45a] (reduction ≥ 5.829442e-6) under a different enclosure;
it is not a replay of their certificate. It was computed from the method descriptions, without reading or running the authors' code.

## Verify

```sh
./verify.sh
```

It clones [superdupercomputer v0.1.3](https://github.com/fortunto2/superdupercomputer/tree/v0.1.3) (crate `romanoff`,
binary `romphase`), runs its tests against [certs/c45-51-profile](../c45-51-profile) and prints the bound at G = 131,072.
Expected last lines:

```
C45 upper bound = 57811966916019030028260781686030578237747017040031120541891/118163829334541077700024139005157455304052247541114191478784 (<= 0.489252652369143526)
PASS
verify: PASS
```

Negative controls (`--control drop331`, `--control inflate-joint`) print FAIL and exit 1; a bad option exits 2.

## Inputs

| Input | Source | Checked |
|---|---|---|
| S2026c surrogate parts, atoms, κ, unit labels | [certs/c45-51-profile](../c45-51-profile), sha256-pinned in the binary | exact known answer 141020067608644857/2⁵⁸ reproduced; the outward rounding of the v1.2.0 computation behind those parts is trusted here (checked in v1.2.0) |
| Event structure and weights | [Tir2026-45a], [NW2026-45ab] | own derivation; activity masses sum exactly to 331·673; reviewed by a separate model |
| Orders ord₃₃₁(2) = 30, ord₆₇₃(2) = 48, base mask laws | recomputed from scratch | brute force over residues |

## Not covered

The pool computation of S2026c itself is not rerun here. No formal (Lean) proof.

## Credit

The checker was written by GPT-6.3 Astra under R. Salavatov's direction from the published method descriptions of [Tir2026-45a]
and [NW2026-45ab] (neither author's code was read or run), and reviewed by a separate Claude Opus agent.
The events are Tiruviluamala's and Wright's.
