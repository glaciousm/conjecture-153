"""Scar under the catalog's definition: 2-kb windows with TA obs/exp < 0.15."""
import sys, numpy as np
src = open("ana.py").read().split("for acc in")[0]
exec(src)
for acc in [k for k in d.files if not k.endswith("_org")]:
    r, gc = oe(d[acc]); ta = r[:, DI.index("TA")]; cg = r[:, DI.index("CG")]
    ok = np.isfinite(ta) & np.isfinite(cg); ta, cg = ta[ok], cg[ok]
    s = ta < 0.15
    print(f"{acc} {str(d[acc+'_org'])}: TA<0.15 in {100*s.mean():.2f}% of {len(ta)} windows", end="")
    if s.sum() > 50:
        h, e = np.histogram(cg[s], bins=np.arange(0, 1.41, 0.1))
        print(f" | CG O/E scar mean {cg[s].mean():.3f} median {np.median(cg[s]):.3f}, rest {cg[~s].mean():.3f}"
              f" | scar windows with CG<0.5: {100*(cg[s]<0.5).mean():.1f}%, with CG>=0.8: {100*(cg[s]>=0.8).mean():.1f}%")
        print("   CG O/E hist inside scar:", " ".join(f"{a:.1f}:{100*b/s.sum():.1f}%" for a, b in zip(e, h)))
    else:
        print()
