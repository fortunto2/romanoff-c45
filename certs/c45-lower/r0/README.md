# A lower bound for Pintz’s R0

**1.9366749103 < R0 < 1.9367786262.** Both endpoints here come from the computations in this package.
The lower endpoint alone contradicts the proposed upper bound 1.93656.

Eriksson reports R₀ > 1.936666046253 and the enclosure 1.936677367451 < R₀ < 1.936832955.
See the [credits and references](../README.md#credits).

## Reproduce the lower endpoint

Use stable Rust and Python 3.10+ with `python-flint` (tested with 0.9.0). From the parent directory run
`./verify.sh --r0`. It needs no final cells. It checks the prime table, rebuilds the two lower-bound outputs
in a temporary directory, compares them with the packaged JSON and takes the exact sum.

For a manual run from this directory, with Cargo’s default target directory, use

```bash
python3 -I check_primes.py
(cd ../engine && cargo build --release -j2)
R=../engine/target/release/romlow
out=$(mktemp -d)
"$R" tails E.tails.in.json "$out/tails.json"
"$R" r0c E.tails.in.json 100000000 1200 > "$out/r0c.json"
python3 -I check_sum.py "$out/tails.json" "$out/r0c.json"
```

## Why the three terms add

For odd squarefree m write o(m) for the order of 2 modulo m, with o(1) = 1, and
f(m) = ∏_{p dividing m} 1/(p−2). R0 is the sum of f(m)/o(m) over these m. All terms are positive.
We use three disjoint subsets.

| Contribution | Stored binary64 value (round-trip decimal) | File |
|---|---:|---|
| (a) `r0a_lo` | 1.935231964476679 | `E.tails.out.json` |
| (b) `r0b_lo` | 0.0011322021667679392 | `E.tails.out.json` |
| (c) `r0c_lo` | 0.00031074370590351114 | `r0c_E_1e8.json` |

1. **Small orders.** Start with m = 1. For each prime of order at most 300, keep both choices
   (include or omit the prime), grouping the weights by the lcm of the orders. Drop states once the lcm
   exceeds 3,000,000. Let w(l) be the retained sum of f(m) for order l. Class (a) contributes ∑ w(l)/l.
2. **One prime of intermediate order.** Multiply a retained m by one listed prime q of order
   300 < t ≤ 1200. Its contribution for a given l is w(l)/((q−2) lcm(l,t)). The sum over q can be
   grouped by t. Any omitted prime would add a positive term.
3. **One prime of higher order.** Multiply a retained m by one prime q < 100,000,000 of order t > 1200.
   The engine sieves q and finds t by dividing factors out of q−1 using modular exponentiation.
   There are 5,760,124 such primes. For each q it evaluates

       W(d) = ∑_{l divisible by d} w(l)/l
       contribution(q) = ∑_{d dividing t} φ(d) W(d) / ((q−2)t)

   This follows from gcd(l,t) = ∑_{d dividing both l and t} φ(d). The `crude` field uses gcd ≥ 1
   and is only a cross-check. The coprime and period-specific fields in `tails` are also unused here.

All lower weights, products, quotients and sums are bounded downward, with denominators bounded upward.
The engine checks that each lcm fits in 64 bits. `check_sum.py` converts the three binary64 outputs to
exact rationals before adding. The result is **17862673212594427779 / 9223372036854775808**
= 1.9366749103493503401… Truncating once gives the strict lower endpoint above.

## Inputs

- `E.tails.in.json` sets the lcm cutoff and points to `primes.json`. The period and excluded primes
  affect auxiliary outputs only. The engine uses correctly rounded binary64 parsing.
- The factor lists come from D. Niedbala Giraudin, Hexagon 2611.00515v1, ancillary files
  `fac300_41e4cdd6.json` (orders 1–300) and `fac1200_fdb_af082adc.json` (orders 301–1200 here).
  For each t, let F(t) be the product of the supplied factors with multiplicities.
  `check_primes.py` checks ∏_{d dividing t} F(d) = 2^t − 1 for every t through 1200.
  By induction this proves F(t) = Φ_t(2).
- The checker uses FLINT’s `fmpz.is_prime()` for primality and repeated doubling modulo p for the
  first return to 1. It counts a prime once, at its exact order. Every prime of order t divides
  2^t − 1 and divides no 2^d − 1 for a proper divisor d of t, so it must occur in F(t).
  All small factors are proved prime. Thus the 721 small primes are complete.
- For 301–1200 the table preparation excludes factors sharing a divisor with t and factors ≥ 10^100.
  The checker verifies that the smaller excluded primes have lower order. It reconstructs all 887
  nonempty groups (3,231 distinct primes), checking the count and exact sum of 1/(q−2) per group.
  For both tables it compares the rational weight with the exact binary64 endpoints, requiring equal
  or adjacent endpoints. It verifies every row and rejects missing or extra rows.
- **Limit of completeness.** The 295 skipped factors ≥ 10^100 enter the product check only.
  Their primality and internal factorization are unchecked. The larger table covers the selected
  factors of the supplied lists. No assumption about the remaining primes is needed for the lower bound.
  The calculation trusts FLINT’s primality proofs, integer arithmetic and IEEE 754 binary64 operations.

## Upper endpoint

`r0up_full_1e10.json` is a byte-for-byte copy of [the upper computation](../r0up.json).
Its `total_up` is 1.9367786261650703. The lower check does not recompute this input.
See [the tail argument](../METHOD.md) and `../engine/src/r0up.rs`. To run it separately from here use

```bash
../engine/target/release/romlow r0up - 10000000000 1200 3000000 1
```
