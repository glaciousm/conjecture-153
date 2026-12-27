"""Flanking-context signature of TA loss and CG loss.
usage: python ctx.py out.npz zip...
Per genome, per window class, accumulates strand-symmetric 6-mer counts.
classes: 0 deep TA scar (TA O/E<0.3) & CG O/E<0.5 | 1 TA scar & CG>=0.5 | 2 no scar (TA>=0.4) & CG<0.5
         3 no scar & CG>=0.7 | 4 other
"""
import sys, zipfile, io, json
import numpy as np

W, K = 2000, 6
LUT = np.full(256, 4, dtype=np.uint8)
for i, c in enumerate("ACGT"):
    LUT[ord(c)] = i
    LUT[ord(c.lower())] = i
POW = 4 ** np.arange(K - 1, -1, -1)


def fasta(zf, member):
    name, chunks = None, []
    with zf.open(member) as fh:
        for line in io.TextIOWrapper(fh, encoding="ascii", errors="replace"):
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def oe2(w):
    """strand-symmetric obs/exp of TA and CG in one window (codes 0..3, 4=N)"""
    v = w[w < 4]
    n = len(v)
    b = np.bincount(v, minlength=4).astype(float)
    fA = (b[0] + b[3]) / (2 * n)
    fC = (b[1] + b[2]) / (2 * n)
    x, y = w[:-1], w[1:]
    ok = (x < 4) & (y < 4)
    m = ok.sum()
    ta = ((x == 3) & (y == 0)).sum() / m
    cg = ((x == 1) & (y == 2)).sum() / m
    return ta / (fA * fA) if fA > 0 else np.nan, cg / (fC * fC) if fC > 0 else np.nan


def main():
    res = {}
    for zp in sys.argv[2:]:
        zf = zipfile.ZipFile(zp)
        names = zf.namelist()
        fna = [n for n in names if n.endswith(".fna")][0]
        rep = [n for n in names if n.endswith("assembly_data_report.jsonl")][0]
        acc = json.loads(zf.read(rep).decode().splitlines()[0])["accession"]
        cnt = np.zeros((5, 4 ** K), dtype=np.int64)
        nwin = np.zeros(5, dtype=np.int64)
        for _, s in fasta(zf, fna):
            a = LUT[np.frombuffer(s.encode("ascii"), dtype=np.uint8)]
            for k in range(len(a) // W):
                w = a[k * W:(k + 1) * W]
                if (w == 4).sum() > 0.1 * W:
                    continue
                ta, cg = oe2(w)
                if not (np.isfinite(ta) and np.isfinite(cg)):
                    continue
                if ta < 0.3:
                    c = 0 if cg < 0.5 else 1
                elif ta >= 0.4:
                    c = 2 if cg < 0.5 else (3 if cg >= 0.7 else 4)
                else:
                    c = 4
                sl = np.lib.stride_tricks.sliding_window_view(w, K)
                good = (sl < 4).all(1)
                idx = (sl[good].astype(np.int64) * POW).sum(1)
                cnt[c] += np.bincount(idx, minlength=4 ** K)
                nwin[c] += 1
        res[acc] = cnt
        res[acc + "_n"] = nwin
        print(acc, "windows per class", nwin.tolist(), flush=True)
    np.savez_compressed(sys.argv[1], **res)


if __name__ == "__main__":
    main()
