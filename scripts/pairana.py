"""Report substitution rates from pairs.py outputs.  usage: python pairana.py pj.pairs.npz ag.pairs.npz"""
import sys
import numpy as np

B = "ACGT"
DI = [a + b for a in B for b in B]
RC = {"A": "T", "C": "G", "G": "C", "T": "A"}


def rcs(s):
    return "".join(RC[c] for c in reversed(s))


def sym(tab):
    """add the reverse-complement view: (aXYb -> PQ) == (rc(aXYb) -> rc(PQ))"""
    out = np.zeros_like(tab, dtype=float)
    for i in range(256):
        k = B[i // 64] + B[i // 16 % 4] + B[i // 4 % 4] + B[i % 4]
        r = rcs(k)
        ri = sum(B.index(c) * 4 ** (3 - j) for j, c in enumerate(r))
        for j, o in enumerate(DI):
            rj = DI.index(rcs(o))
            out[i, j] = tab[i, j] + tab[ri, rj]
    return out


def idx4(k):
    return sum(B.index(c) * 4 ** (3 - j) for j, c in enumerate(k))


def rate(tab, anc, outs):
    """rate of anc dinucleotide -> any of outs, over all flanks; returns rate, n"""
    rows = [idx4(a + anc + b) for a in B for b in B]
    n = tab[rows].sum()
    x = tab[rows][:, [DI.index(o) for o in outs]].sum()
    return x / n if n else float("nan"), n


def profile(tab, anc, outs):
    p = {}
    for a in B:
        for b in B:
            k = a + anc + b
            if k > rcs(k):
                continue
            r = tab[idx4(k)]
            n = r.sum()
            p[a + anc.lower() + b] = (r[[DI.index(o) for o in outs]].sum() / n if n else np.nan, n)
    return p


def base_rate(tab, frm, to, excl_prev=None, excl_next=None):
    """single-base change at the first centre base X of aXYb (flank a before, Y after)."""
    num = den = 0.0
    for a in B:
        for y in B:
            if excl_prev and a == excl_prev:
                continue
            if excl_next and y == excl_next:
                continue
            for b in B:
                r = tab[idx4(a + frm + y + b)].reshape(4, 4)        # query X, query Y
                den += r.sum()
                num += r[B.index(to)].sum()
    return num / den, den


profs = {}
for path in sys.argv[1:]:
    z = np.load(path)
    pairs = z["pairs"]
    print(f"\n===== {path}: {len(pairs)} copy pairs, {int(pairs[:,6].sum())} aligned columns, "
          f"mean divergence {pairs[:,7].sum()/pairs[:,6].sum():.3f}")
    for c, label in ((0, "query window CG o/e < 0.5"), (1, "query window CG o/e >= 0.5"), (2, "all")):
        raw = z["table"].sum(0) if c == 2 else z["table"][c]
        if raw.sum() < 5000:
            continue
        t = sym(raw)
        print(f"--- {label}: {int(raw.sum())} dinucleotide sites")
        for anc, outs, name in (("TA", ["TG", "CA"], "TA -> TG/CA"), ("TG", ["TA"], "TG -> TA (reverse)"),
                                ("CG", ["TG", "CA"], "CG -> TG/CA"), ("TG", ["CG"], "TG -> CG (reverse)"),
                                ("AA", ["AG"], "AA -> AG (control)"), ("CC", ["CT"], "CC -> CT (control)")):
            r, n = rate(t, anc, outs)
            print(f"   {name:22s} {100*r:6.2f}%   (n={int(n/2)})")
        r, n = base_rate(t, "A", "G", excl_prev="T")
        print(f"   A->G where not in TA   {100*r:6.2f}%")
        r, n = base_rate(t, "C", "T", excl_next="G")
        print(f"   C->T where not in CG   {100*r:6.2f}%")
        for anc in ("TA", "CG"):
            p = profile(t, anc, ["TG", "CA"])
            profs[(path, label, anc)] = p
            print(f"   {anc} loss by flank: " + "  ".join(f"{k}:{100*v[0]:.0f}%" for k, v in sorted(p.items(), key=lambda kv: -kv[1][0])))
    m = (pairs[:, 0] >= 15) & (pairs[:, 2] >= 15)
    if m.sum() > 30:
        fta, fcg = pairs[m, 1] / pairs[m, 0], pairs[m, 3] / pairs[m, 2]
        fc = pairs[m, 5] / np.maximum(pairs[m, 4], 1)
        print(f"--- per pair (n={m.sum()}): corr(TA-loss, CG-loss) {np.corrcoef(fta, fcg)[0,1]:+.2f}; "
              f"corr(TA-loss, control) {np.corrcoef(fta, fc)[0,1]:+.2f}; corr(CG-loss, control) {np.corrcoef(fcg, fc)[0,1]:+.2f}")
        for lo, hi in ((0, .2), (.2, .5), (.5, .8), (.8, 1.01)):
            s = (fta >= lo) & (fta < hi)
            if s.sum() > 10:
                print(f"     TA-loss {lo:.1f}-{hi:.1f}: pairs {s.sum():5d}  median CG-loss {np.median(fcg[s]):.2f}  "
                      f"CG-loss<0.1 in {100*(fcg[s]<0.1).mean():.0f}%  >0.5 in {100*(fcg[s]>0.5).mean():.0f}%  control {np.median(fc[s]):.3f}")

print("\n===== flank-profile correlations (pearson; 10 contexts)")
keys = [k for k in profs if all(v[1] > 200 for v in profs[k].values())]
for i in range(len(keys)):
    for j in range(i + 1, len(keys)):
        a, b = profs[keys[i]], profs[keys[j]]
        ka = sorted(a)
        x = np.array([a[k][0] for k in ka])
        y = np.array([b[k[0] + keys[j][2].lower() + k[3]][0] for k in ka])
        print(f"  {keys[i][0][-12:-10]} {keys[i][2]} [{keys[i][1][-18:]:>18s}]  x  {keys[j][0][-12:-10]} {keys[j][2]} [{keys[j][1][-18:]:>18s}]  {np.corrcoef(x, y)[0,1]:+.2f}")
