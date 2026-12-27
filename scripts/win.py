"""Per-window dinucleotide statistics for genome zips from NCBI datasets.
usage: python -I win.py out.npz zip1 zip2 ...
Writes, per genome, an array of 2-kb windows: counts of 4 bases, 16 dinucleotides, gene-overlap bp.
"""
import sys, zipfile, json, io, re
import numpy as np

W = 2000
LUT = np.full(256, 4, dtype=np.uint8)
for i, c in enumerate("ACGT"):
    LUT[ord(c)] = i
    LUT[ord(c.lower())] = i


def read_fasta(zf, member):
    seqs = {}
    name, chunks = None, []
    with zf.open(member) as fh:
        for line in io.TextIOWrapper(fh, encoding="ascii", errors="replace"):
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def read_genes(zf, member):
    genes = {}
    with zf.open(member) as fh:
        for line in io.TextIOWrapper(fh, encoding="utf-8", errors="replace"):
            if line.startswith("#"):
                continue
            p = line.split("\t")
            if len(p) > 4 and p[2] == "gene":
                genes.setdefault(p[0], []).append((int(p[3]) - 1, int(p[4])))
    return genes


def main():
    out = sys.argv[1]
    res = {}
    for zp in sys.argv[2:]:
        zf = zipfile.ZipFile(zp)
        names = zf.namelist()
        fna = [n for n in names if n.endswith(".fna")][0]
        gff = [n for n in names if n.endswith(".gff")]
        rep = [n for n in names if n.endswith("assembly_data_report.jsonl")][0]
        meta = json.loads(zf.read(rep).decode().splitlines()[0])
        org = meta.get("organism", {}).get("organismName", "?")
        acc = meta.get("accession", "?")
        seqs = read_fasta(zf, fna)
        genes = read_genes(zf, gff[0]) if gff else None
        rows = []
        total = 0
        for name, s in seqs.items():
            a = LUT[np.frombuffer(s.encode("ascii"), dtype=np.uint8)]
            total += len(a)
            n = len(a) // W
            if n == 0:
                continue
            cov = None
            if genes is not None:
                cov = np.zeros(len(a), dtype=np.uint8)
                for st, en in genes.get(name, []):
                    cov[st:en] = 1
            for k in range(n):
                w = a[k * W:(k + 1) * W]
                if (w == 4).sum() > 0.1 * W:
                    continue
                base = np.bincount(w, minlength=5)[:4]
                x, y = w[:-1], w[1:]
                ok = (x < 4) & (y < 4)
                di = np.bincount((x[ok].astype(np.int64) * 4 + y[ok]), minlength=16)
                g = int(cov[k * W:(k + 1) * W].sum()) if cov is not None else -1
                rows.append(np.concatenate([base, di, [g]]))
        arr = np.array(rows, dtype=np.int64)
        res[acc] = arr
        print(acc, org, "bases", total, "contigs", len(seqs), "windows", len(arr), "gff", bool(gff), flush=True)
        res[acc + "_org"] = np.array(org)
    np.savez_compressed(out, **res)


main()
