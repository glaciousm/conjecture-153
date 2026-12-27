import sys, itertools, numpy as np
d = np.load(sys.argv[1]); B = "ACGT"; RC = {"A":"T","C":"G","G":"C","T":"A"}
def sym(c):  # add reverse-complement counts
    idx = np.arange(4**6); digs = [(idx // 4**(5-i)) % 4 for i in range(6)]
    rc = sum((3 - digs[5-i]) * 4**(5-i) for i in range(6))
    return c + c[rc]
def tab(c): return sym(c.astype(float)).reshape([4]*6)
def prof(c, r, center, flank):
    """log2 ratio, class vs ref, of flank distribution around surviving `center` sites,
    corrected for the classes' base composition. flank=1 or 2."""
    X, Y = B.index(center[0]), B.index(center[1])
    out = {}
    fc = c.sum(axis=(1,2,3,4,5)); fc /= fc.sum(); fr = r.sum(axis=(1,2,3,4,5)); fr /= fr.sum()
    cc = c[:, :, X, Y, :, :]; rr = r[:, :, X, Y, :, :]
    if flank == 1: cc = cc.sum(axis=(0,3)); rr = rr.sum(axis=(0,3))
    cc = cc / cc.sum(); rr = rr / rr.sum()
    for fl in itertools.product(range(4), repeat=2*flank):
        e = np.prod([fc[i] for i in fl]) / np.prod([fr[i] for i in fl])
        key = "".join(B[i] for i in fl[:flank]) + center.lower() + "".join(B[i] for i in fl[flank:])
        out[key] = np.log2(cc[fl] / rr[fl] / e)
    return out
def corr(p, q):
    k = sorted(p); a = np.array([p[x] for x in k]); b = np.array([q[x] for x in k])
    ra, rb = a.argsort().argsort(), b.argsort().argsort()
    return np.corrcoef(a, b)[0,1], np.corrcoef(ra, rb)[0,1]
PJ, AG, PT = (tab_ for tab_ in (d["GCA_008632985.1"], d["GCA_014885115.2"], d["GCF_000150955.2"]))
T = lambda g, cls: sum(tab(g[i]) for i in cls)
for fl in (1, 2):
    P = {
     "Pj CG  (scar+CGlow vs normal)": prof(T(PJ,[0]), T(PJ,[3]), "CG", fl),
     "Pj CG  (scar, CG kept vs normal)": prof(T(PJ,[1]), T(PJ,[3]), "CG", fl),
     "Pj TA  (scar vs normal)": prof(T(PJ,[0,1]), T(PJ,[3]), "TA", fl),
     "Ag CG  (CGlow vs normal)": prof(T(AG,[2]), T(AG,[3]), "CG", fl),
     "Ag TA  (CGlow vs normal) [null]": prof(T(AG,[2]), T(AG,[3]), "TA", fl),
     "Pt CG  (CGlow vs normal)": prof(T(PT,[2]), T(PT,[3]), "CG", fl),
    }
    print(f"\n=== flank +-{fl}: {len(next(iter(P.values())))} contexts ===")
    if fl == 1:
        ks = sorted(P["Ag CG  (CGlow vs normal)"])
        for name, p in P.items():
            k2 = sorted(p); print(f"{name:34s}", " ".join(f"{x}:{p[x]:+.2f}" for x in k2 if x <= "".join(RC[c] for c in reversed(x.upper())).replace(x[1:3].upper(), x[1:3]) or True)[:400])
    names = list(P)
    print("pearson / spearman between profiles (flank letters matched):")
    for i in range(len(names)):
        for j in range(i+1, len(names)):
            a = {k[:fl]+k[fl+2:]: v for k, v in P[names[i]].items()}; b = {k[:fl]+k[fl+2:]: v for k, v in P[names[j]].items()}
            pr, sr = corr(a, b); print(f"  {names[i]:34s} x {names[j]:34s} {pr:+.2f} / {sr:+.2f}")
    for name, p in P.items(): print(f"  spread(sd of log2) {name:34s} {np.std(list(p.values())):.3f}")
