import sys
import numpy as np

d = np.load(sys.argv[1])
B = "ACGT"
DI = [a + b for a in B for b in B]
RC = {"A": "T", "C": "G", "G": "C", "T": "A"}


def oe(arr):
    """per-window observed/expected for all 16 dinucleotides, strand-symmetric"""
    base = arr[:, :4].astype(float)
    di = arr[:, 4:20].astype(float)
    bs = base + base[:, ::-1]                      # A<->T, C<->G
    sym = np.zeros_like(di)
    for i, x in enumerate(DI):
        j = DI.index(RC[x[1]] + RC[x[0]])
        sym[:, i] = di[:, i] + di[:, j]
    fb = bs / bs.sum(1, keepdims=True)
    fd = sym / sym.sum(1, keepdims=True)
    exp = np.stack([fb[:, B.index(x[0])] * fb[:, B.index(x[1])] for x in DI], 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = fd / exp
    gc = fb[:, 1] + fb[:, 2]
    return r, gc


for acc in [k for k in d.files if not k.endswith("_org")]:
    arr = d[acc]
    org = str(d[acc + "_org"])
    r, gc = oe(arr)
    ta, cg = r[:, DI.index("TA")], r[:, DI.index("CG")]
    print("\n==", acc, org, "windows", len(arr))
    h, e = np.histogram(ta, bins=np.arange(0, 1.61, 0.1))
    print(" TA O/E hist:", " ".join(f"{a:.1f}:{100*b/len(ta):.1f}%" for a, b in zip(e, h)))
    h, e = np.histogram(cg, bins=np.arange(0, 1.61, 0.1))
    print(" CG O/E hist:", " ".join(f"{a:.1f}:{100*b/len(cg):.1f}%" for a, b in zip(e, h)))
    for cut in (0.3, 0.4, 0.5):
        s = ta < cut
        if s.sum() < 20:
            print(f" TA<{cut}: {100*s.mean():.2f}% of windows (too few)")
            continue
        print(f" TA<{cut}: {100*s.mean():.2f}% windows | CG O/E scar {np.nanmean(cg[s]):.3f} vs rest {np.nanmean(cg[~s]):.3f}"
              f" | GC scar {gc[s].mean():.3f} rest {gc[~s].mean():.3f}")
    if acc.startswith("GCA_008632985"):
        s = ta < 0.4
        print(" all dinucleotide O/E (scar / rest), cut 0.4:")
        print("  " + "  ".join(f"{x}:{np.nanmean(r[s,i]):.2f}/{np.nanmean(r[~s,i]):.2f}" for i, x in enumerate(DI)
                              if x <= RC[x[1]] + RC[x[0]]))
        # GC-matched comparison
        print(" GC-matched CG O/E (scar / rest):")
        for lo in np.arange(0.30, 0.60, 0.04):
            m = (gc >= lo) & (gc < lo + 0.04)
            a, b = m & s, m & ~s
            if a.sum() > 30 and b.sum() > 30:
                print(f"  GC {lo:.2f}-{lo+0.04:.2f}: {np.nanmean(cg[a]):.3f} (n={a.sum()}) / {np.nanmean(cg[b]):.3f} (n={b.sum()})")
        print(f" corr(TA,CG) all {np.corrcoef(ta, cg)[0,1]:.3f}; within scar {np.corrcoef(ta[s], cg[s])[0,1]:.3f}; within rest {np.corrcoef(ta[~s], cg[~s])[0,1]:.3f}")
    g = arr[:, 20]
    if g.max() >= 0:
        free, genic = g == 0, g >= 1000
        print(f" gene-free windows {100*free.mean():.1f}%: CG O/E {np.nanmean(cg[free]):.3f}, TA O/E {np.nanmean(ta[free]):.3f}"
              f" | genic (>=50% gene) CG {np.nanmean(cg[genic]):.3f}, TA {np.nanmean(ta[genic]):.3f}")
        low = cg < 0.5
        print(f" windows with CG O/E<0.5: {100*low.mean():.2f}% overall; {100*low[free].mean():.2f}% of gene-free; TA O/E in those {np.nanmean(ta[low]) if low.sum() else float('nan'):.3f}")
