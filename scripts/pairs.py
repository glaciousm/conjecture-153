"""Substitutions between depleted repeat copies (queries) and undepleted copies of the same repeat (targets).
usage: python pairs.py prefix mode out.npz        mode = ta | cg   (see prep.py)
The undepleted copy stands in for the ancestor. For every target dinucleotide XY with one flanking base on
each side (aXYb), counts what the depleted copy has at XY.
table[c, aXYb (256), query dinucleotide (16)], c = 0: query window CG obs/exp < 0.5, 1: >= 0.5
pairs[:, :] = nTA, TA->TG|CA, nCG, CG->TG|CA, nAA+nTT, AA->AG|TT->CT, aligned columns, mismatches, query CG o/e, query TA o/e
"""
import sys, gzip, re
import numpy as np

W = 2000
pref, mode, out = sys.argv[1:4]
MAXT, MINLEN = 3, 500
code = {"A": 0, "C": 1, "G": 2, "T": 3, "a": 0, "c": 1, "g": 2, "t": 3}
LUT = np.full(256, 4, dtype=np.int8)
for k, v in code.items():
    LUT[ord(k)] = v

genome = {}
name = None
with open(pref + ".fa") as fh:
    for line in fh:
        if line[0] == ">":
            name = line[1:].strip()
        else:
            genome[name] = LUT[np.frombuffer(line.strip().encode(), dtype=np.uint8)]
cls = np.load(pref + ".cls.npz")
CS = re.compile(r":(\d+)|\*([acgtn])([acgtn])|\+([acgtn]+)|-([acgtn]+)")


def target_ok(tn, ts, te):
    t = cls[tn][ts // W:(te - 1) // W + 1]
    if len(t) == 0 or not np.isfinite(t).all():
        return False
    return (t[:, 0] >= 0.4).all() if mode == "ta" else ((t[:, 1] >= 0.7).all() and (t[:, 0] >= 0.4).all())


def walk(tn, ts, te, cs):
    t = genome[tn][ts:te].astype(np.int8)
    q = t.copy()
    p = 0
    for m in CS.finditer(cs):
        if m.group(1):
            p += int(m.group(1))
        elif m.group(2):
            q[p] = code.get(m.group(3), 4) if m.group(3) != "n" else 4
            p += 1
        elif m.group(4):
            if p > 0:
                q[p - 1] = 4
            if p < len(q):
                q[p] = 4
        else:
            n = len(m.group(5))
            q[p:p + n] = 4
            p += n
    return t, q


table = np.zeros((2, 256, 16), dtype=np.int64)
pairs = []


def flush(qn, alns):
    if not alns:
        return
    alns.sort(key=lambda x: -x[0])
    qc, qk = qn.rsplit(":", 1)
    qta, qcg = cls[qc][int(qk)]
    c = 0 if qcg < 0.5 else 1
    for _, tn, ts, te, cs in alns[:MAXT]:
        t, q = walk(tn, ts, te, cs)
        v = (t < 4) & (q < 4)
        ok = v[:-3] & v[1:-2] & v[2:-1] & v[3:]
        t4 = (t[:-3].astype(np.int64) * 64 + t[1:-2] * 16 + t[2:-1] * 4 + t[3:])[ok]
        q2 = (q[1:-2].astype(np.int64) * 4 + q[2:-1])[ok]
        tab = np.bincount(t4 * 16 + q2, minlength=4096).reshape(256, 16)
        table[c] += tab
        d = tab.reshape(4, 16, 4, 16).sum(axis=(0, 2))          # target dinucleotide x query dinucleotide
        TA, CG, TG, CA, AA, AG, TT, CT = 12, 6, 14, 4, 0, 2, 15, 7
        pairs.append([d[TA].sum(), d[TA, TG] + d[TA, CA], d[CG].sum(), d[CG, TG] + d[CG, CA],
                      d[AA].sum() + d[TT].sum(), d[AA, AG] + d[TT, CT], v.sum(), (t[v] != q[v]).sum(), qcg, qta])


cur, alns, nal = None, [], 0
with gzip.open(pref + ".paf.gz", "rt") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        qn, tn, ts, te, nm = f[0], f[5], int(f[7]), int(f[8]), int(f[9])
        if qn != cur:
            flush(cur, alns)
            cur, alns = qn, []
        if int(f[10]) < MINLEN:
            continue
        qc, qk = qn.rsplit(":", 1)
        if qc == tn and ts < (int(qk) + 1) * W and te > int(qk) * W:
            continue
        if not target_ok(tn, ts, te):
            continue
        cs = next(x[5:] for x in f[12:] if x.startswith("cs:Z:"))
        alns.append((nm, tn, ts, te, cs))
        nal += 1
flush(cur, alns)
pairs = np.array(pairs, dtype=float)
np.savez_compressed(out, table=table, pairs=pairs)
print(pref, "qualifying alignments", nal, "pairs used", len(pairs), "aligned columns", int(pairs[:, 6].sum()) if len(pairs) else 0)
