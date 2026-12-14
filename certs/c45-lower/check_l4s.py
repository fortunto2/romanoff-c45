"""Separate evaluator of the L_4S lower bound for Romanoff's constant from exported final cells.

It shares no code with the Rust engine (engine/src/l4s.rs). From the definitions it recomputes:
the modulus checks (primes, multiplicative orders, cluster coprimality), P_lin and P_quad as exact rationals,
the constants ka = P_lin/ln 2 and kb = 8 C0 P_quad/ln^2 2 from rational bounds on ln 2, the exact state
distribution of the last slice group, the cluster distributions and their merge into bins (exact rationals). It
uses the supplied weights to check aggregate moments, then uses the cells, theta and C0 to evaluate

    d >= sum over (cell, last-group state, cluster bin) of  max_j [2A/(j+1) - B/(j(j+1))]

with A a lower bound and B an upper bound for every atom. For normal results we use γ_m = mu/(1−mu),
u = 2⁻⁵³, with m the maximum number of rounded operations along a product and summation path. See METHOD §7 for
the outward factors and the absolute underflow allowance. We compare 200 sampled singleton evaluations with
exact rationals by default. Each singleton has its own widening and floor. The separate Python + numpy kernel
takes 70-90 CPU-min for 32768 cells.

    python check_l4s.py --run RUN.json --cells DUMP [--procs 8] [--sample 200]

RUN.json: the engine input (order, kc, theta, c0, optional spec); DUMP.bin/DUMP.json: the exported cells.
"""

from __future__ import annotations

import argparse
import json
import math
import random
from fractions import Fraction as Fr
from multiprocessing import Pool
from pathlib import Path

import numpy as np

U = 2.0**-53

# L_4S (Eriksson): slice groups (n, m, primes, coprime) and cluster primes, typed from his table
GROUPS = [
    (16, 64, [3, 5, 17, 257, 641], False),
    (9, 36, [7, 13, 73, 19, 37, 109], False),
    (25, 100, [31, 11, 41, 601, 251], False),
    (7, 28, [127, 43, 29, 113], False),
    (11, 44, [23, 89, 683, 397, 2113], False),
    (13, 52, [8191, 2731, 53, 157, 1613], False),
    (17, 68, [131071, 43691, 137, 953], False),
    (19, 76, [524287, 229, 457], True),
    (23, 92, [47, 178481, 277], True),
    (47, 188, [2351, 4513, 283], True),
]
CLUSTERS = [233, 1103, 2089, 223, 13367, 431, 9719, 6361, 439, 2687, 167, 11447, 3391, 263, 359, 1433, 383, 1399,
            479, 1913, 5737, 503, 719, 839, 863, 3449, 887, 983]


def ln2_bounds(n: int = 60) -> tuple[Fr, Fr]:
    """ln 2 = 2 atanh(1/3) = sum_{j>=0} 2/((2j+1) 3^(2j+1)); the partial sum to n terms is a lower bound and the
    tail is at most the next term times 9/8 (geometric ratio <= 1/9)"""
    lo = sum(Fr(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(n))
    return lo, lo + Fr(2, (2 * n + 1) * 3 ** (2 * n + 1)) * Fr(9, 8)


LN2_LO, LN2_HI = ln2_bounds()


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d, s = d // 2, s + 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def order2(q: int) -> int:
    """multiplicative order of 2 mod q, by trial over the divisors of q - 1"""
    m = q - 1
    ds = sorted({d for i in range(1, math.isqrt(m) + 1) if m % i == 0 for d in (i, m // i)})
    return next(d for d in ds if pow(2, d, q) == 1)


def dn(x: float) -> float:
    return math.nextafter(x, -math.inf)


def up(x: float) -> float:
    return math.nextafter(x, math.inf)


def fdn(x: Fr) -> float:
    """the largest float <= x"""
    f = float(x)
    return f if Fr(f) <= x else dn(f)


def fup(x: Fr) -> float:
    f = float(x)
    return f if Fr(f) >= x else up(f)


def check_modulus(groups, clusters):
    """every prime prime and distinct; m_G = 4 n_G with the n_G pairwise coprime; every order divides m_G; in a coprime
    group n_G is an odd prime coprime to P_base dividing every order; cluster orders prime and coprime to P_base and to
    the coprime groups' n_G; returns P_base"""
    allp = [q for g in groups for q in g[2]] + list(clusters)
    assert len(set(allp)) == len(allp), "primes not distinct"
    assert all(is_prime(q) and q > 2 for q in allp), "a modulus prime is not an odd prime"
    pbase = 1
    for n, m, ps, cop in groups:
        for q in ps:
            o = order2(q)
            assert m % o == 0, f"group {n}: ord_{q}(2) = {o} does not divide {m}"
        if not cop:
            pbase = math.lcm(pbase, m)
    cop_n = math.prod(g[0] for g in groups if g[3])
    for i, (n, m, ps, cop) in enumerate(groups):
        assert m == 4 * n, f"group {n}: m = 4n"
        for n2, _, _, _ in groups[i + 1:]:
            assert math.gcd(n, n2) == 1, f"groups {n}, {n2} share a factor"
        if cop:  # a coprime group: odd prime n dividing every order in it, coprime to the base period
            assert is_prime(n) and n > 2 and math.gcd(n, pbase) == 1, f"coprime group {n}"
            assert all(order2(q) % n == 0 for q in ps), f"coprime group {n}: n must divide every order"
    for q in clusters:
        o = order2(q)
        assert is_prime(o) and math.gcd(o, pbase * cop_n) == 1, f"cluster prime {q}: ord {o}"
    return pbase, allp


def group_states(n: int, m: int, ps: list[int]):
    """exact distribution of (|S_r|, C_{r,r'}(d)) over k mod prod ps, for a base group: x mod m allowed iff
    2^x != k mod q for every q; S_r = allowed x with x = r mod 4. Returns {(s tuple, C tuple): count}, ds."""
    full = (1 << m) - 1
    dist = {full: 1}
    for q in ps:
        o = order2(q)
        excl = []
        for e in range(o):
            mask = 0
            for x in range(e, m, o):
                mask |= 1 << x
            excl.append(mask)
        nd = {}
        for mask, w in dist.items():
            nd[mask] = nd.get(mask, 0) + w * (q - o)
            for em in excl:
                k = mask & ~em
                nd[k] = nd.get(k, 0) + w
        dist = nd
    ds = [d for d in range(1, m + 1) if m % d == 0]
    out = {}
    for mask, w in dist.items():
        xs = [x for x in range(m) if mask >> x & 1]
        s = tuple(sum(1 for x in xs if x % 4 == r) for r in range(4))
        cnt = {}
        for d in ds:
            res = [[0] * d for _ in range(4)]
            for x in xs:
                res[x % 4][x % d] += 1
            cnt[d] = tuple(sum(res[r][a] * res[r2][a] for a in range(d)) for r in range(4) for r2 in range(4))
        key = (s, tuple(cnt[d] for d in ds))
        out[key] = out.get(key, 0) + w
    assert sum(out.values()) == math.prod(ps)
    return out, ds


def collision_means(n: int, m: int, ps: list[int]):
    """exact E_k[C_{r,r'}(d)] / n^2 of one group for every divisor d of m and r, r' mod 4: x survives q unless
    2^x = k (mod q); the pair (x, x + delta) survives q with probability 1 - 1/q if ord_q(2) | delta, else 1 - 2/q"""
    os_ = [order2(q) for q in ps]
    w = [math.prod(Fr(q - 1, q) if dl % o == 0 else Fr(q - 2, q) for q, o in zip(ps, os_)) for dl in range(m)]
    out = {}
    for d in (d for d in range(1, m + 1) if m % d == 0):
        for r in range(4):
            for r2 in range(4):
                out[(d, r, r2)] = Fr(m, 4) * sum(w[dl] for dl in range(m) if dl % 4 == (r - r2) % 4 and dl % d == 0) / (n * n)
    return out


def cluster_bins(clusters, kc: int):
    """clusters by prime order p: distribution of s_p = p - #distinct excluded classes (exact counts); the product
    over clusters merged into kc bins by c0 = prod s_p/p (sorted by conditional mean, cut at mass quantiles).
    Returns exact rationals (w, w c0, w c1) per bin, c1 = prod (s_p/p)^2."""
    byp = {}
    for q in clusters:
        byp.setdefault(order2(q), []).append(q)
    bins = [(Fr(1), Fr(1), Fr(1))]
    for p in sorted(byp):  # ascending prime order of 2
        cnt = {0: 1}  # number of distinct excluded classes -> count
        for q in byp[p]:
            nc = {}
            for k, w in cnt.items():
                nc[k] = nc.get(k, 0) + w * (q - p + k)  # none (q - p ways) or an already excluded class (k)
                if k < p:
                    nc[k + 1] = nc.get(k + 1, 0) + w * (p - k)
            cnt = nc
        tot = math.prod(byp[p])
        assert sum(cnt.values()) == tot
        nb = []
        for w, a0, b1 in bins:
            for k, c in cnt.items():
                x = Fr(p - k, p)
                pw = Fr(c, tot)
                nb.append((w * pw, a0 * pw * x, b1 * pw * x * x))
        if len(nb) > kc:
            nb.sort(key=lambda t: t[1] / t[0])
            wsum = sum(t[0] for t in nb)
            merged = [[Fr(0), Fr(0), Fr(0)] for _ in range(kc)]
            cum = Fr(0)
            for w, a0, b1 in nb:
                k = min(int((cum + w / 2) / wsum * kc), kc - 1)
                cum += w
                merged[k][0] += w
                merged[k][1] += a0
                merged[k][2] += b1
            nb = [tuple(t) for t in merged if t[0] > 0]
        bins = nb
    assert sum(t[0] for t in bins) == 1
    return bins


def sym_list():
    return [(r, r2, 1 if r == r2 else 2) for r in range(4) for r2 in range(r, 4)]


G_STATE = {}


def _init(state):
    G_STATE.update(state)


def eval_cells(rng):
    """lower bound of the sum over atoms of the cells in [lo, hi); returns (sum lower, sum of A, count)"""
    st = G_STATE
    cells = st["cells"][rng[0]:rng[1]]
    s_lo, s_hi, chi = st["s_lo"], st["s_hi"], st["chi"]  # states: (S,4), (S,4), (S, nd*10) incl. multiplicity/16
    a0, a1, b1 = st["a0"], st["a1"], st["b1"]  # bins (K,)
    ka, kb, theta = st["ka"], st["kb"], st["theta"]
    nv = chi.shape[1]
    tot, tot_a = [], []
    for row in cells:
        c_slo, c_shi, v = row[1:5], row[5:9], row[9:9 + nv]
        # s of the atom: 4-term dot product, then x 1/4 (exact for normal results)
        sl = (s_lo @ c_slo) * 0.25 * (1 - 8 * U)
        sh = (s_hi @ c_shi) * 0.25 * (1 + 8 * U)
        # q: nv-term dot product (mu/16 folded into chi, itself an upper bound)
        q = (chi @ v) * (1 + (nv + 8) * U)
        # A = ka s a0: 3 factors; B = kb (q b1 + theta sh a1): at most four operations before widening
        A = np.multiply.outer(ka * sl, a0) * (1 - 6 * U)
        B = (np.multiply.outer(kb * q, b1) + np.multiply.outer(kb * theta * sh, a1)) * (1 + 8 * U)
        with np.errstate(divide="ignore", invalid="ignore"):
            j = np.where(A > 0, np.minimum(np.maximum(np.ceil(B / A), 1.0), 2.0**40), 1.0)
        best = np.zeros_like(A)
        for jj in (j - 1, j, j + 1):
            jj = np.maximum(jj, 1.0)
            t1 = A * (2.0 / (jj + 1)) * (1 - 4 * U)
            t2 = B / (jj * (jj + 1)) * (1 + 4 * U)
            best = np.maximum(best, t1 - t2 - 4 * U * (t1 + t2))
        n = best.size
        # the relative bounds above hold for normal numbers. Below 2^-1022 a sum is exact and a product or quotient
        # errs by <= 2^-1075 absolute; for fixed j there are at most 2*nv + 30 of them, each later multiplied by factors
        # whose product is < 2^20, so its absolute error is < 2^-1000: subtract n * 2^-1000, then one step down
        tot.append(math.nextafter(float(best.sum()) * (1 - (n + 2) * U) - n * 2.0**-1000, -math.inf))
        tot_a.append(float(A.sum()))
    return math.nextafter(math.fsum(tot), -math.inf), math.fsum(tot_a), len(cells)


def exact_atom(row, si, k, ex):
    """the same atom in exact rationals (cell floats taken as exact); returns max_j G_j"""
    c_slo = [Fr(x) for x in row[1:5]]
    c_shi = [Fr(x) for x in row[5:9]]
    v = [Fr(x) for x in row[9:]]
    sl = sum(c_slo[r] * ex["s_lo"][si][r] for r in range(4)) / 4
    sh = sum(c_shi[r] * ex["s_hi"][si][r] for r in range(4)) / 4
    q = sum(v[i] * ex["chi"][si][i] for i in range(len(v)))
    _, wa0, wb1 = ex["bins"][k]
    A = ex["ka"] * sl * wa0
    B = ex["kb"] * (q * wb1 + ex["theta"] * sh * wa0)
    j = max(1, math.ceil(B / A)) if A > 0 else 1
    return max(Fr(0), max(2 * A / (jj + 1) - B / (jj * (jj + 1)) for jj in (max(1, j - 1), j, j + 1)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--cells", required=True, help="DUMP prefix: DUMP.bin and DUMP.json")
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--sample", type=int, default=200)
    ap.add_argument("--limit", type=int, default=None, help="evaluate only the first N cells (testing)")
    a = ap.parse_args()
    run = json.loads(Path(a.run).read_text())
    meta = json.loads(Path(a.cells + ".json").read_text())
    if run.get("spec"):
        groups = [(g[0], g[1], list(g[2]), g[3]) for g in run["spec"]["groups"]]
        clusters = list(run["spec"]["clusters"])
    else:
        groups, clusters = GROUPS, CLUSTERS
    pbase, allp = check_modulus(groups, clusters)
    assert sorted(run["order"]) == list(range(len(groups))) and meta["order"] == run["order"]
    assert meta["theta"] == run["theta"] and meta["c0"] == run["c0"] and meta["kc"] == run["kc"]
    assert run["c0"] >= 0.66016181584686957  # C0 = prod (1 - 1/(p-1)^2) = 0.6601618158468695739...
    plin = math.prod(Fr(q, q - 1) for q in allp)
    pquad = math.prod(Fr(q, q - 2) for q in allp)
    ka_x = plin / LN2_HI
    kb_x = 8 * Fr(run["c0"]) * pquad / (LN2_LO * LN2_LO)
    theta = Fr(run["theta"])
    print(f"modulus: {len(allp)} primes, P_base {pbase}, P_lin {float(plin):.12f}, P_quad {float(pquad):.12f}")

    last = run["order"][-1]
    n, m, ps, cop = groups[last]
    assert not cop
    states, ds = group_states(n, m, ps)
    assert ds == meta["ds"], (ds, meta["ds"])
    tot = math.prod(ps)
    syms = sym_list()
    assert [[float(r), float(r2), float(mu)] for r, r2, mu in syms] == meta["sym"]
    s_lo, s_hi, chi, ex_slo, ex_shi, ex_chi = [], [], [], [], [], []
    for (s, cs), cnt in states.items():
        p = Fr(cnt, tot)
        es = [p * Fr(s[r], n) for r in range(4)]
        ec = [p * cs[di][4 * r + r2] * mu / (n * n * 16) for di in range(len(ds)) for (r, r2, mu) in syms]
        ex_slo.append(es)
        ex_shi.append(es)
        ex_chi.append(ec)
        s_lo.append([fdn(x) for x in es])
        s_hi.append([fup(x) for x in es])
        chi.append([fup(x) for x in ec])
    print(f"last group H{n}: {len(states)} states over {tot} residues")
    bins = cluster_bins(clusters, run["kc"])
    a0 = np.array([fdn(t[1]) for t in bins])
    a1 = np.array([fup(t[1]) for t in bins])
    b1 = np.array([fup(t[2]) for t in bins])
    print(f"cluster bins: {len(bins)}, E[c0] {float(sum(t[1] for t in bins)):.16f}, E[c1] {float(sum(t[2] for t in bins)):.16f}")

    raw = np.fromfile(a.cells + ".bin", dtype="<f8")
    width = 9 + len(ds) * 10
    assert raw.size == meta["ncells"] * width
    cells = raw.reshape(meta["ncells"], width)
    assert np.all(np.isfinite(cells)), "nonfinite cell entry"
    assert np.all(cells[:, 5:] >= 0) and np.all(cells[:, 1:5] <= cells[:, 5:9])
    # the engine rounds a zero lower bound down to -denormal; s >= 0, so 0 is an equally valid lower bound
    print(f"negative s_lo entries clamped to zero: {np.count_nonzero(cells[:, 1:5] < 0)}")
    cells[:, 1:5] = np.maximum(cells[:, 1:5], 0.0)
    if a.limit:
        cells = cells[: a.limit]
    # checks of the cells against exact values, in exact rational arithmetic over the stored floats: the masses are
    # nonnegative and sum to 1 (to 1e-12: they are nearest-rounded and unused by the bound), and for every r the sum
    # of the lower slice values is <= E[prod |S_r|/n] <= the sum of the upper values (exact, no tolerance)
    assert np.all(cells[:, 0] >= 0)
    e_s = math.prod(Fr(q - 1, q) for g in groups if g is not groups[last] for q in g[2])
    mass = sum(Fr(float(x)) for x in cells[:, 0])
    los = [sum(Fr(float(x)) for x in cells[:, 1 + r]) for r in range(4)]
    his = [sum(Fr(float(x)) for x in cells[:, 5 + r]) for r in range(4)]
    print(f"cells: {cells.shape[0]}, mass {float(mass):.15f}; E[s_r] exact {float(e_s):.15f}, "
          f"lo {[float(x) for x in los]}, hi {[float(x) for x in his]}")
    if not a.limit:
        assert abs(mass - 1) < Fr(1, 10**12), "cell masses must sum to 1"
        assert all(lo <= e_s <= hi for lo, hi in zip(los, his)), "slice sums must bracket the exact expectation"

    # the collision tensors in expectation: sum over cells of V[d][e] must be >= the exact
    # E[sum_g b_eff(g) prod_{G != last} C^G(gcd(g, m_G))/n_G^2] restricted to gcd(g, m_last) = d, computed here from
    # the definitions and the weights b_eff of run.json (these sums do not verify individual cells or merges)
    ecs = {gi: collision_means(g[0], g[1], g[2]) for gi, g in enumerate(groups) if gi != last}
    syms_i = [(r, r2) for r, r2, _ in syms]
    expv = [[Fr(0)] * 10 for _ in ds]
    divs = [g for g in range(1, math.isqrt(pbase) + 1) if pbase % g == 0]
    divs = sorted(set(divs + [pbase // g for g in divs]))
    gs = sorted(e["g"] for e in run["bg"])
    assert gs == divs, f"the weights must list every divisor of P_base exactly once ({len(gs)} vs {len(divs)})"
    assert all(math.isfinite(e["b_eff"]) and e["b_eff"] >= 0 for e in run["bg"])
    assert next(e for e in run["bg"] if e["g"] == 1)["b_eff"] >= 1, "the weight of g = 1 includes m = 1"
    for e in run["bg"]:
        g = e["g"]
        assert pbase % g == 0 and e["b_eff"] >= 0
        di = ds.index(math.gcd(g, m))
        for ei, (r, r2) in enumerate(syms_i):
            v = Fr(e["b_eff"])
            for gi, G in enumerate(groups):
                if gi != last:
                    v *= ecs[gi][(math.gcd(g, G[1]), r, r2)]
            expv[di][ei] += v
    worst_v = 0.0
    if not a.limit:
        for di in range(len(ds)):
            for ei in range(10):
                got = sum(Fr(float(x)) for x in cells[:, 9 + di * 10 + ei])
                assert got >= expv[di][ei], f"V[{ds[di]}][{ei}] below its exact expectation"
                if expv[di][ei] > 0:
                    worst_v = max(worst_v, float((got - expv[di][ei]) / expv[di][ei]))
        print(f"V column sums >= exact expectations; largest excess {worst_v:.3e} (relative)")

    ka, kb = fdn(ka_x), fup(kb_x)
    state = {
        "cells": cells, "s_lo": np.array(s_lo), "s_hi": np.array(s_hi), "chi": np.array(chi),
        "a0": a0, "a1": a1, "b1": b1, "ka": ka, "kb": kb, "theta": up(float(theta)),
    }
    step = max(1, cells.shape[0] // (a.procs * 16))
    rngs = [(i, min(i + step, cells.shape[0])) for i in range(0, cells.shape[0], step)]
    with Pool(a.procs, initializer=_init, initargs=(state,)) as pool:
        parts = pool.map(eval_cells, rngs)
    d = dn(math.fsum(p[0] for p in parts) * (1 - (len(parts) + 2) * U))
    e_a = math.fsum(p[1] for p in parts)

    # exact spot check: random atoms recomputed in rationals must be >= the singleton lower bound
    _init(state)
    ex = {"s_lo": ex_slo, "s_hi": ex_shi, "chi": ex_chi, "bins": bins, "ka": ka_x, "kb": kb_x, "theta": theta}
    rnd = random.Random(20261214)
    worst = math.inf
    for _ in range(a.sample):
        c, si, k = rnd.randrange(cells.shape[0]), rnd.randrange(len(s_lo)), rnd.randrange(len(bins))
        row = cells[c]
        one = dict(G_STATE)
        one.update(s_lo=state["s_lo"][si:si + 1], s_hi=state["s_hi"][si:si + 1], chi=state["chi"][si:si + 1],
                   a0=a0[k:k + 1], a1=a1[k:k + 1], b1=b1[k:k + 1], cells=cells[c:c + 1])
        G_STATE.update(one)
        f, _, _ = eval_cells((0, 1))
        G_STATE.update(state)
        e = exact_atom(row, si, k, ex)
        assert Fr(f) <= e, f"atom ({c},{si},{k}): float {f} > exact {float(e)}"
        if e > 0:
            worst = min(worst, float((e - Fr(f)) / e))
    print(json.dumps({"d_lower": d, "e_a": e_a, "cells": int(cells.shape[0]), "states": len(s_lo), "bins": len(bins),
                      "sample_atoms": a.sample, "sample_min_rel_slack": worst}))


if __name__ == "__main__":
    main()
