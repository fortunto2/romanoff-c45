# The lower bound on L_4S: argument and checks

**Credit.** The method below is Eriksson's [E2026]:
- the modulus L_4S;
- the 4-slice CRT factorization (§3);
- the coprime-order folding with the weights B_g^eff (§4);
- the conditional moment contraction into Jensen cells: kd-tree on the slice vector, divisor-indexed collision
  tensors, cluster moment bins (§6);
- the class decomposition of the singular series (§5).

The indicator inequality is Pintz's, in Tomar's per-class second-moment form (§1). Ours:
- all 1008 divisors g of P_base tracked (Eriksson tracks 103 and puts the rest in the linear tail);
- the retained class-(b) terms with q < 10^6 assigned to g with an upper folding multiplier;
- the tail bound θ at X = 10^10 (§5);
- the last slice group kept exact;
- the engine and the separate evaluator.

## 1. Framework (Tomar / Pintz, tier 1)

For an odd squarefree modulus l, with P = ord_l(2) and k mod l:
- U_k = {a mod P : (2^a - k, l) = 1}, s_k = |U_k|, S_{k,g} = #{(a, a') in U_k^2 : a = a' (mod g)}.
- A_k = P_lin/ln2 * s_k/P, where P_lin = prod_{q|l} q/(q-1).
- B_k = 8 C_0 P_quad/ln2^2 * Q_k/P^2, where P_quad = prod q/(q-2), Q_k = sum_{g|P} B_g S_{k,g}, and
  B_g = sum over odd squarefree m coprime to l with gcd(e_m, P) = g of g/(e_m prod_{q|m} (q-2)), e_m = ord_m(2).

Then d >= (1/l) sum_k Phi(A_k, B_k), Phi(A, B) = sup_{j>=1} [2A/(j+1) - B/(j(j+1))]. Here 8 is the Selberg
constant, and C_0 <= 0.660161816 is the twin-prime constant, 0.66016181584686957392... (OEIS A005597). This is
Pintz's indicator inequality with a class-dependent j, as in Tomar's Prop. 4.2. The supremum is over positive
integers j. Any positive integer j gives a valid lower bound. For A = 0 the supremum is zero.
For A > 0 the Python evaluator centers its window at max(1, ceil(B/A)), capped at 2⁴⁰ in the vectorized computation.
The Rust engine tests nearby positive integers using floor(B/max(A, 10⁻³⁰⁰)) as its starting estimate.
Equal residues mod P are included because distinct exponents can coincide modulo P.

**Linear tail.** Any part of B_g that is not tracked contributes at most θ s_k/P inside Q_k/P^2, because
g S_{k,g} <= P s_k. Here θ is an upper bound for that part of the coprime singular-series mass.

## 2. The modulus

L_4S is Eriksson's set of 71 primes:
- **Ten slice groups G** with m_G = 4 n_G and the n_G pairwise coprime. Every order of 2 in a group divides m_G.
  - Seven base groups: n = 16, 9, 25, 7, 11, 13, 17, so P_base = lcm m_G = 245044800.
  - Three coprime groups: n = 19, 23, 47. Each n is prime, coprime to P_base, and divides every order in its group.
- **21 clusters** of primes whose order of 2 is a prime coprime to P_base * 19 * 23 * 47.

The evaluator asserts all of this from the definitions.

## 3. Factorization (Lemma 1)

By CRT, a mod P corresponds to (r = a mod 4; x_G mod m_G with x_G = r mod 4; y_p mod p).

For g | P_base:
- |U_k ∩ (4Z + r)| = prod_G |S^G_r| * prod_p s_p;
- S_{k,g}/P^2 = (1/16) sum_{r,r'} prod_G C^G_{r,r'}(gcd(g, m_G))/n_G^2 * prod_p (s_p/p)^2,

where C^G_{r,r'}(d) = #{x in S_r, y in S_r' : x = y mod d}. Each group enforces r = r' (mod gcd(g, 4)) by
itself. A coprime group needs only d | 4. So a residue's data is a product of independent per-group states (s_r and
C(d), exact integers) and per-cluster values s_p.

## 4. Folding (Lemma 2)

Take m such that e_m is divisible by coprime-order primes p (19, 23, 47, cluster orders). Let G = g h with
g = gcd(e_m, P_base) and h the product of those p. Then

G S_{k,G} <= g * prod_{p|h} p/(p - m_p) * S_{k,g},

where m_p is the number of modulus primes whose order p divides. Each such p divides P exactly once.
- In a cluster, at most m_p classes are removed, so p s_p <= p s_p^2/(p - m_p).
- In H19/H23/H47, each slice of Z/p loses at most m_p elements. Identify both slices with their projections modulo p before taking the intersection.
  Then |S_r ∩ S_r'| <= min(s_r, s_r') <= s_r s_r'/(p - m_p).

Hence B_g may be replaced by B_g^eff, summed over gcd(e_m, P_base), with the multiplier. For class (b) we use
mult(lcm(L, t)) <= mult(L) mult(t), which is an upper bound. It is strict when L and t share a coprime-order prime,
since the factor is then counted twice.

## 5. Weights and the tail θ

Write f(m) = ∏_{p|m} 1/(p−2) and e₁ = 1. Split the odd primes q < X coprime to l into A and B
according as t_q = ord_q(2) is <= H or > H. Take H = 1200,
X = 10^10 and LMAX = 3·10^6. Every odd squarefree m coprime to l falls in exactly one class:

- **(a) all prime factors in A, branch kept.** An lcm DP over the A-primes enumerates the possible values
  L = lcm of orders <= LMAX with the weight w(L) = sum of f(m) over those m. Each contributes w(L)/L. Grouped by
  g = gcd(L, P_base) and folded (§4), this gives B_g^eff for all 1008 g.
- **stop: all factors < X, A-part with lcm > LMAX.** Then e_m > LMAX, and the total is at most
  Delta * prod_A (1 + f(p)) * prod_B (1 + f(p)) / LMAX, where Delta sums the prefix weights at the first
  crossing of LMAX. The full products over A and B bound the cost of all extensions.
- **(b) kept A-part times exactly one prime q of B.** Here e_m = lcm(L, t_q), and
  1/lcm(L, t) = (1/(L t)) sum_{d | gcd(L, t)} phi(d).
  - For q < Y = 10^6 these terms are assigned to g = lcm(gcd(L, P_base), gcd(t, P_base)), with the folding
    multiplier bounded as in §4.
  - For q >= Y they go into θ as β = sum β_q, where β_q = f(q) sum_L w(L)/lcm(L, t_q).
- **γ: kept A-part, two or more primes of B, q the largest B factor.** Include every q in B, even q < Y.
  Since e_m >= lcm(L, t_q),
  γ <= sum_q β_q (prod_{r in B, r < q} (1 + f(r)) - 1).
- **δ: some prime factor q >= X, q the largest.** Then e_m >= t_q, and the rest of m is any m' with all prime
  factors below q, coprime to l. So δ <= sum_{q >= X} F(q)/t_q, with F(u) = Mcop(u)/(u - 2) and
  Mcop(u) = prod_{3 <= p < u, p ∤ l} (1 + f(p)). This sum is bounded with three lemmas.
  - (L1) [Rosser–Schoenfeld (1962), Thm 8](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=7)
    bounds ∏_{p≤x} p/(p−1) between exp(γ_E) times cl(x) and exp(γ_E) times c(x) here, where
    cl(x) = log x − 1/(2 log x) and c(x) = log x + 1/(2 log x).
    Also ∏_{p≥X} (1 − (p−1)⁻²) > 1 − 1/(2X−4) by summing over even p−1 ≥ X.
    Since 1+f(p) = (p/(p−1))/(1−(p−1)⁻²), write K₀ = Mcop(X)/(cl(X−1)(1−1/(2X−4))). For q ≥ X these bounds give
    F(q) ≤ D(q) = K₀ c(q)/(q−2). D decreases on [X−1,∞), by differentiation.
  - (L2) [Montgomery–Vaughan (1973)](https://doi.org/10.1112/S0025579300004708)
    gives π(x+y) − π(x) ≤ 2y/log y for the intervals below.
  - (L3) A prime q with ord_q(2) = t divides Φ_t(2) < 2^(φ(t)+2). Indeed the cyclotomic
    product formula gives 2^φ(t) times a product of (1−2⁻ᵈ) with exponents in {−1,0,1}.
    The product ∏_{d≥1}(1−2⁻ᵈ) exceeds 1/4 since the factors for d ≥ 2 have product
    greater than 1−∑_{d≥2}2⁻ᵈ = 1/2. Thus fewer than (φ(t)+2)/log₂ Y primes of order t exceed Y.

Use the binary64 boundaries Y_k and integer cutoffs T_k verified by `check_delta.py`. Starting at
Y_0 = X−1, multiply by 1.25 with rounding until Z = Y_K > 10^40. Take the floor of twice the rounded
square root of Y_k (90 of 311 cutoffs differ from the real floors).

- In block (Y_k,Y_{k+1}], orders t > T_k cost at most D(Y_k)/T_k times the prime count bound (L2).
- For t ≤ T_k choose the first j with t ≤ T_j. Then j ≤ k and q > Y_j, so that slice uses D(Y_j).
  This also covers q > Z with t ≤ T_K. Apply (L3) at Y_j and sum over a < t ≤ b, where b = T_j
  and a is the preceding cutoff or zero. The sum of φ(t)/t is at most min(b−a, c(b−a)+210),
  with c = ∏_{p≤7}(1−p⁻²). Keeping only the prime factors ≤ 7 gives a periodic majorant of
  period 210 and mean c. The sum of 1/t is at most log(b/a) for a > 0 and 1+log b for a = 0.
- For the remaining q > Z with t > √q, sum D(n)/√n over integers n > Z. Here Z is an integer.
  Integrating K₀(1+3/Z)(log x+1)x⁻³ᐟ² from Z gives K₀(1+3/Z)(2 log Z+6)/√Z.
- For T_K < t ≤ √q, primality gives q > t². Apply (L3) at t² and use D(t²). The term per t is
  at most K₀ log(2)·1.004/t² since (1+2/t)(1+1/(2 log²(t²)))/(1−2/t²) < 1.004 for t > T_K > 10²⁰.
  Summing gives at most K₀ log(2)·1.004/T_K.

θ covers β(q ≥ Y) + γ + δ + stop for m coprime to L_4S (`bg.json`, `l4s-bg`).
A separate run with no excluded primes gives R0 < 1.9367786262 (`r0up.json`, `r0up`).
See `engine/src/r0up.rs` and `engine/src/l4s.rs` (`class_a_bg`, `class_b_bg`).

**Floating point in the tail.**
- Finite upper bounds use directed rounding, with a downward bound on the subtrahend in γ.
  The same rounded-up β_q enters both segment sums. After multiplying the first by the product
  from earlier segments, the difference bounds
  ∑ β_q (product−1) from above. Diagnostics use ordinary sums. The analytic part δ is checked separately.
- In δ, the floating-point evaluation (libm log and sqrt, ordinary arithmetic) carries a relative margin 1 + 1e-9,
  applied two to four times. `check_delta.py` recomputes δ for both saved results in interval arithmetic (256 bits,
  logarithms checked by an atanh series, the block grid and cutoffs rebuilt exactly as the engine's binary64 values)
  with no margin: every saved part exceeds its interval's upper end, by at least 2.0e-9 relative.

## 6. Jensen cells

Groups are processed in a fixed order. Cells (sets of state tuples of the groups so far) are merged by a kd-tree on
the slice vector. The last group (H9, 9889 states) is never merged.

The first moment and every tracked collision term are products of functions of independent group states. So their
conditional means over a cell propagate exactly through each merge. Phi is a supremum of affine maps, hence convex,
nondecreasing in A, nonincreasing in B, and positively homogeneous. For every cell C:

E[Phi(A, B) | C] >= Phi(E[A | C], E[B | C]) >= Phi(A_C^-, B_C^+).

Homogeneity lets the evaluation run in mass form. Any positive integer j per atom gives a lower bound.
Clusters enter as bins of (c0 = prod s_p/p, c1 = prod (s_p/p)^2), with
first and second moments kept separately.

## 7. Rounding (outward)

Assume IEEE binary64, round to nearest with gradual underflow, and ordinary binary64 dot products.
Values are in mass form (probability × mean). A uses lower slice bounds. Q, V and the θ s term use
upper bounds. Rust widens inputs (probabilities, s/n, C/n²) with nextafter.

**The first nine groups.** The product of their residue counts is below 2³¹⁷ and ∏ n_G² is below 2⁷⁵.
Each nonzero exact contribution to a collision entry includes at least one state tuple with integer
counts ≥ 1 and, when weighted, a coefficient ≥ 2⁻²⁶. Thus it is at least 2⁻⁴¹⁸. The same lower estimate
applies to nonzero slice contributions. Over nine stages, even allowing 10¹³ operations along any one path per stage,
normal relative errors including widenings cost less than a factor of two
(each γ_{10¹³} and each relative widening is below 0.002). Products carrying positive
mathematical mass therefore stay normal. For the upper bound, terms of zero mathematical mass may be
discarded in this argument since all computed upper terms are nonnegative.

Rust rounds a zero lower bound down to −2⁻¹⁰⁷⁴. A state with zero slice count has a lower endpoint
of magnitude at most 2·2⁻¹⁰⁷⁴. Positive lower factors are at most one. A single negative factor only
decreases a nonnegative sum. There are fewer than 2²⁹ candidates per stage (at most 32768 × 9889).
Even allowing a factor 2³² per stage for summation, widening and rounding, nine stages leave any
negative endpoint smaller in magnitude than 2⁻⁷⁸⁰. Its product with a negative state endpoint rounds
to zero. This applies also at the final group. Python clamps negative exported lower endpoints to zero
(13,471 entries in the published cells).

For normal results use γ_m = mu/(1−mu), u = 2⁻⁵³, for m rounded operations along a path
(Higham, *Accuracy and Stability of Numerical Algorithms*, §§3.1, 4.2). A recursive sum of N
nonnegative products of k factors has relative error at most γ_{N+k} in any order. For the Rust
merge sums k ≤ 3. The final merge allows for all 1008 weights per candidate. Rust widens by
(N+8)U with U = 1.2·10⁻¹⁶ ≥ 1.08u, enough even for the reciprocal correction since N < 10¹³.

**Final evaluation for a fixed j.**
- In Python a dot product of N pairs has path length at most N, with N = 4 or 90. The factors
  1 ± 8u and 1 + 98u cover the dot and rounded rescaling. A uses two products and 1 − 6u.
  The longest B path before widening by 1 + 8u has four operations.
- Below 2⁻¹⁰²² a sum is exact and a nearest-rounded product or quotient errs by at most 2⁻¹⁰⁷⁵
  absolute. A directed step moves by 2⁻¹⁰⁷⁴. For each fixed j at most 2·90 + 30 undirected
  products or quotients per atom can contribute such an error. Subsequent factors have product
  below 2²⁰ (ka, kb, θ, last group, bins). The error is below 2⁻¹⁰⁰⁰ even after taking the maximum.
  Both implementations subtract n·2⁻¹⁰⁰⁰ per cell of n atoms and round down one step.
- For n = 9889 × 128 the Python cell sum is safe since (1+u)ⁿ(1−(n+2)u) < 1 including rescaling.
  We assume math.fsum is within one adjacent float on this build. Each partial total is stepped down
  and the final sum is widened and stepped down. The 200 sampled singleton evaluations have their own
  widening and floor. They do not compare the full matrix kernel results bit for bit.
- Phi: fl(c1 a) - fl(c2 b) - 4 U (c1 a + c2 b) in the engine and - 4 u (c1 a + c2 b) in the evaluator (the two products,
  the subtraction and the correction each err by at most u (c1 a + c2 b)), floored at 0 (the supremum over j is >= 0).
- Constants: ka = P_lin/ln2_hi rounded down, kb = 8 C0 P_quad/ln2_lo^2 rounded up. The evaluator takes ln 2 from the
  series 2 atanh(1/3).
- θ is the sum of its four parts, rounded up.
- Input parsing: the engine reads `run.json` with correctly rounded float parsing (serde_json `float_roundtrip`), and
  the evaluator with Python's `json`, so every input float is the one written.

## 8. Checks

| check | result |
|---|---|
| per-group counts sum to prod q; E[\|S_r\|/n] = prod(1 - 1/q) | all ten groups, 15 digits |
| cluster moments E[c0], E[c1] | agree with Eriksson's exported certificate to 15 digits (0.957467610898691 and 0.917166499299530) |
| tail coprime to L_4S at X = 5e8 against Eriksson's budget | α 1.00491825, R0a_eff 1.00500258, β 9.882147e-5, γ 1.445934e-5: equal to the printed digits |
| brute force (compensated sum) vs engine, merges off (`romlow l4s-check`) | In a reference run the engine was below brute force by 4.19e-15 (tiny, 103,845 residues), 4.41e-15 (small, 1,349,985) and 5.20e-15 (medium, 4,589,949). These cases test contraction and folding with synthetic weights. |
| folding inequality, brute force, every k and g \| P | worst ratio 1.0 (holds, tight) |
| merged engine vs unmerged, small modulus | On tiny with two cluster bins, limits 2, 8 and 32 gave approximately 0.08660, 0.09317 and 0.094587. |
| evaluator vs engine on the same cells | tiny 0.0945873542483681 vs 0.09458735424836731, tiny merged 0.09317023235281213 vs 0.0931702323528111 |
| sums of V over the final cells vs exact expectations from the definitions and `run.json` weights | every one of the 90 columns >= its exact value (evaluator assertion) |

## 9. Eriksson's value

Eriksson's exported floating-point tier-1 value is 0.111362506657. His outward-padded rational certificate gives
d >= 0.111362415425114, reported as 0.111362.
