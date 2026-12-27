# Conjecture 153: is the CG loss in the *Psammoneis japonica* scar a second process?

An independent, purely computational check on one entry of the Claude Conjectures catalog:
[genome-gazing/153](https://conjectures.claude.com/genome-gazing/153), "Hypermutation of untranscribed DNA may
have depleted TA dinucleotides across two-fifths of a diatom genome".

Nothing here is experimental. It uses four public genome assemblies and about 300 lines of numpy.

## Question

The scarred windows of *P. japonica* are also strongly depleted in CG. Is that the same process that removed
TA, or a separate, ordinary CG decay acting on the same silenced DNA?

## Data

| Assembly | Species | Role |
|---|---|---|
| GCA_008632985.1 | *Psammoneis japonica* | the scarred genome |
| GCA_014885115.2 | *Asterionellopsis glacialis* | diatom with CG-poor regions and no TA scar |
| GCF_000150955.2 | *Phaeodactylum tricornutum* | compact control |
| GCF_000149405.2 | *Thalassiosira pseudonana* | compact control |

## Method

- Non-overlapping 2-kb windows; windows with more than 10% N dropped.
- Observed/expected ratio of each dinucleotide, strand-symmetric: f(XY) / (f(X) f(Y)).
- "Scar" here means TA obs/exp below a fixed cutoff. This is looser than the catalog's definition: it marks
  47% (cutoff 0.3) to 53% (cutoff 0.4) of windows, against the catalog's 36%.
- Context fingerprint: among the CG (or TA) sites that survive in depleted windows, the distribution of the
  flanking bases, relative to normal windows of the same genome and corrected for base composition.

## Results

1. **The scar replicates.** TA obs/exp in *P. japonica* is bimodal; 29% of windows are below 0.1. The three
   other genomes have under 1% of windows below 0.4.
2. **CG is depleted in the scar**: mean CG obs/exp 0.43 in scarred windows against 0.94 elsewhere, and the gap
   holds within GC-content bins.
3. **In *P. japonica* the two depletions are tightly coupled.** Window-level correlation of TA and CG obs/exp
   is 0.82; 97.8% of CG-poor windows (below 0.5) lie in the deep TA scar; CG falls steadily as TA falls.
4. **CG decay exists without TA decay.** *A. glacialis* has 23% CG-poor windows with normal TA (correlation
   −0.01). The compact controls have about 1% or fewer.
5. **The CG loss carries the fingerprint of ordinary CG decay, not of the TA process.** With one flanking
   base on each side, the surviving-CG context profile of the *P. japonica* scar correlates 0.86 with the
   CG-only decay of *A. glacialis* and 0.83 with that of *P. tricornutum* (those two correlate 0.97 with each
   other). It correlates −0.45 with the TA profile of the same scar. In all three genomes CG survives best in
   GCGC and CCGG and worst in TCGA, ACGA and TCGT.
6. **The TA process has its own strong context preference.** Surviving TA sites are enriched in TTAA
   (log2 +1.9) and CTAA/TTAG (+1.2), and depleted in ATAT (−1.7) and ATAC/GTAT (−1.5).

## Reading

Results 4 and 5 favour two processes acting on the same DNA: a TA-specific one, which is the conjecture, and
the CG decay that other diatoms show without any TA scar. Result 3 fits that reading if both act on
untranscribed DNA, and does not by itself show a shared mechanism.

## Limits

- Survivor context profiles mix mutation preference with the sequence composition of the repeat families
  that make up the depleted windows. Matching profiles across three species argues against a pure
  composition effect but does not exclude it.
- With two flanking bases per side (256 contexts) the *P. japonica* to *A. glacialis* correlation falls to
  0.40 (Spearman 0.56).
- The *P. tricornutum* CG-poor class has only 151 windows.
- No methylation data and no read-level mutation spectra were used. Either would test this directly.
- The catalog entry already notes that second alleles are equally frequent at CG and TA sites in the scar.

## Reproduce

```bash
bash scripts/fetch.sh                      # downloads the four assemblies into data/
cd scripts
python win.py ../win.npz ../data/*.zip     # per-window counts
python ana.py ../win.npz                   # results/windows.txt
python crosstab.py ../win.npz              # results/crosstab.txt
python ctx.py ../ctx.npz ../data/GCA_008632985.1.zip ../data/GCA_014885115.2.zip ../data/GCF_000150955.2.zip
python ctxana.py ../ctx.npz                # results/context.txt
```

Requires Python 3 and numpy.
