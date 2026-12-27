"""Write genome FASTA and a FASTA of query windows for the repeat-copy analysis.
usage: python prep.py zip out_prefix mode     mode = ta (query: TA O/E < 0.15) or cg (query: CG O/E < 0.5, TA >= 0.4)
Also writes <prefix>.cls.npz: per contig, per 2-kb window, TA and CG obs/exp (nan if window dropped)."""
import sys, zipfile
import numpy as np
from ctx import fasta, oe2, LUT, W

zp, pref, mode = sys.argv[1:4]
zf = zipfile.ZipFile(zp)
fna = [n for n in zf.namelist() if n.endswith(".fna")][0]
cls, nq = {}, 0
with open(pref + ".fa", "w") as g, open(pref + ".q.fa", "w") as q:
    for name, s in fasta(zf, fna):
        s = s.upper()
        g.write(f">{name}\n{s}\n")
        a = LUT[np.frombuffer(s.encode("ascii"), dtype=np.uint8)]
        n = len(a) // W
        t = np.full((n, 2), np.nan)
        for k in range(n):
            w = a[k * W:(k + 1) * W]
            if (w == 4).sum() > 0.1 * W:
                continue
            t[k] = oe2(w)
            ta, cg = t[k]
            hit = (ta < 0.15) if mode == "ta" else (cg < 0.5 and ta >= 0.4)
            if hit:
                q.write(f">{name}:{k}\n{s[k * W:(k + 1) * W]}\n")
                nq += 1
        cls[name] = t
np.savez_compressed(pref + ".cls.npz", **cls)
print(pref, "queries", nq)
