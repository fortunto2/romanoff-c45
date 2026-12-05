"""Fold dp_seed2 --parts files into one running sum, so the parts do not fill the disk.

  python3 fold_parts.py PARTS_DIR ACC_DIR [--loop SECONDS]      fold, then truncate folded parts
  python3 fold_parts.py PARTS_DIR ACC_DIR --emit CUT M0          print the histogram (print_out2 format)

A part file is: cap i64, c U256, m1 U384, m2 U384, en u64, pr u64, nnz u64, then nnz x (v i64, U256).
U256 = two little-endian u128 (lo, hi) = four LE u64 words; U384 = six LE u64 words.
Bins are summed in a dense array of 32-bit limbs held in u64 (8 limbs per U256): each add is < 2^32,
so 2^32 parts fit without a carry. The few scalars are exact Python ints. Exact ints come back only
in --emit. The accumulator (ACC_DIR/acc.npz + acc.json) keeps the set of folded chunk ids, so a crash
between saving it and truncating a part never counts that part twice. A folded part is truncated to
0 bytes, not deleted: dp_seed2 skips a chunk whose part file exists, so a rerun does not recompute it.
"""

import json
import os
import struct
import sys
import time

import numpy as np

HDR = 8 + 32 + 48 + 48 + 24
BATCH = int(os.environ.get("FOLD_BATCH", "40"))
WORKERS = int(os.environ.get("FOLD_WORKERS", "1"))
REC = np.dtype([("v", "<i8"), ("w", "<u8", (4,))])


def u256(b: bytes) -> int:
    return sum(x << (64 * i) for i, x in enumerate(struct.unpack("<4Q", b)))


def u384(b: bytes) -> int:
    return sum(x << (64 * i) for i, x in enumerate(struct.unpack("<6Q", b)))


def load(accd: str):
    jp = os.path.join(accd, "acc.json")
    if not os.path.exists(jp):
        return {"done": [], "cap": None, "c": "0", "m1": "0", "m2": "0", "en": 0, "pr": 0}, None
    with open(jp) as f:
        meta = json.load(f)
    limbs = np.load(os.path.join(accd, "acc.npz"))["limbs"]
    if limbs.shape[1] == 8 and limbs.shape[0] != 8:  # old (cap+1, 8) layout -> (8, cap+1)
        limbs = np.ascontiguousarray(limbs.T)
    return meta, limbs


def save(accd: str, meta: dict, limbs: np.ndarray) -> None:
    os.makedirs(accd, exist_ok=True)
    tmpz = os.path.join(accd, "acc.tmp.npz")
    np.savez(tmpz, limbs=limbs)
    os.replace(tmpz, os.path.join(accd, "acc.npz"))
    tmpj = os.path.join(accd, "acc.json.tmp")
    with open(tmpj, "w") as f:
        json.dump(meta, f)
        f.flush()
        os.fsync(f.fileno())
    # acc.json is the commit point: it names the folded chunks and is written after the limbs
    os.replace(tmpj, os.path.join(accd, "acc.json"))


def _sum_parts(paths: list[str]) -> tuple:
    """Sum a group of part files: (cap, c, m1, m2, en, pr, limbs). Runs in a worker process."""
    cap0, c, m1, m2, en_t, pr_t, limbs = None, 0, 0, 0, 0, 0, None
    mask = np.uint64(0xFFFFFFFF)
    for p in paths:
        with open(p, "rb") as f:
            d = f.read()
        cap = struct.unpack_from("<q", d, 0)[0]
        en, pr, nnz = struct.unpack_from("<3Q", d, HDR - 24)
        if len(d) != HDR + 40 * nnz:
            raise ValueError(f"{p}: size {len(d)} != {HDR + 40 * nnz}")
        if cap0 is None:
            cap0 = cap
            limbs = np.zeros((8, cap + 1), dtype=np.uint64)  # limb-major: each add is contiguous
        if cap != cap0:
            raise ValueError(f"{p}: cap {cap} != {cap0}")
        c += u256(d[8:40])
        m1 += u384(d[40:88])
        m2 += u384(d[88:136])
        en_t += en
        pr_t += pr
        r = np.frombuffer(d, dtype=REC, count=nnz, offset=HDR)
        v, w = r["v"], r["w"]
        if nnz and (v.min() < 0 or v.max() > cap):
            raise ValueError(f"{p}: bin out of range")
        if nnz > 1 and not bool(np.all(np.diff(v) > 0)):
            raise ValueError(
                f"{p}: bins not strictly increasing"
            )  # dense scatter needs distinct bins
        dense = np.zeros(cap + 1, dtype=np.uint64)
        for i in range(4):  # u64 word i -> limbs 2i (low 32) and 2i+1 (high 32)
            dense[v] = w[:, i] & mask
            limbs[2 * i] += dense
            dense[v] = w[:, i] >> np.uint64(32)
            limbs[2 * i + 1] += dense
    return cap0, c, m1, m2, en_t, pr_t, limbs


def fold_once(parts: str, accd: str, batch: int = 40, workers: int = 1) -> int:
    meta, limbs = load(accd)
    done = set(meta["done"])
    new = []
    for name in sorted(os.listdir(parts)):
        if not (name.startswith("part") and name.endswith(".bin")):
            continue  # skips .tmp files still being written
        k = int(name[4:-4])
        p = os.path.join(parts, name)
        if os.path.getsize(p) == 0:
            continue
        if k in done:  # folded by a run stopped before its truncate: free the space now
            os.truncate(p, 0)
            continue
        new.append((k, p))
        if len(new) >= batch:
            break
    if not new:
        return 0
    groups = [[p for _, p in new[i::workers]] for i in range(workers)]
    groups = [g for g in groups if g]
    if len(groups) == 1:
        results = [_sum_parts(groups[0])]
    else:
        from concurrent.futures import ProcessPoolExecutor

        with ProcessPoolExecutor(len(groups)) as ex:
            results = list(ex.map(_sum_parts, groups))
    c, m1, m2 = int(meta["c"]), int(meta["m1"]), int(meta["m2"])
    for cap, gc, g1, g2, en, pr, gl in results:
        if meta["cap"] is None:
            meta["cap"] = cap
        if cap != meta["cap"]:
            raise ValueError(f"cap {cap} != {meta['cap']}")
        if limbs is None:
            limbs = np.zeros((8, cap + 1), dtype=np.uint64)
        limbs += gl  # limb sums stay < 2^32 * parts: no carry needed
        c, m1, m2 = c + gc, m1 + g1, m2 + g2
        meta["en"] += en
        meta["pr"] += pr
    meta["done"] = sorted(done | {k for k, _ in new})
    meta["c"], meta["m1"], meta["m2"] = str(c), str(m1), str(m2)
    save(accd, meta, limbs)  # durable before any part is truncated
    for _, p in new:
        os.truncate(p, 0)
    return len(new)


def emit(accd: str, cut: int, m0: int) -> None:
    meta, limbs = load(accd)
    c, m1, m2 = int(meta["c"]), int(meta["m1"]), int(meta["m2"])
    nz = np.nonzero(limbs.any(axis=0))[0]
    total = c
    lines = []
    for v in nz:
        x = sum(int(limbs[j, v]) << (32 * j) for j in range(8))
        total += x
        if cut < 0 or v <= cut:
            lines.append(f"{v} {x}")
        else:  # bins in (cut, cap] join the aggregate, as print_out2 does
            c += x
            m1 += x * int(v)
            m2 += x * int(v) * int(v)
    if total != m0:
        sys.exit(f"total {total} != M0 {m0}")
    if c:
        lines.append(f"# above {cut} {c} {m1} {m2}")
    sys.stdout.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    parts, accd = sys.argv[1], sys.argv[2]
    if "--emit" in sys.argv:
        i = sys.argv.index("--emit")
        emit(accd, int(sys.argv[i + 1]), int(sys.argv[i + 2]))
    elif "--loop" in sys.argv:
        every = int(sys.argv[sys.argv.index("--loop") + 1])
        while True:
            t0 = time.time()
            n = fold_once(parts, accd, batch=BATCH, workers=WORKERS)
            print(time.strftime("%H:%M:%S"), "folded", n, f"in {time.time() - t0:.0f}s", flush=True)
            if n < BATCH:  # a full batch means a backlog: fold the next one at once
                time.sleep(every)
    else:
        print("folded", fold_once(parts, accd))
