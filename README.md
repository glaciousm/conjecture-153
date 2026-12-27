# Conjecture 153: is the CG loss in the *Psammoneis japonica* scar a second process?

An independent, purely computational check on one entry of the Claude Conjectures catalog:
[genome-gazing/153](https://conjectures.claude.com/genome-gazing/153), "Hypermutation of untranscribed DNA may
have depleted TA dinucleotides across two-fifths of a diatom genome".

Nothing here is experimental. It uses five public genome assemblies, numpy and minimap2.

## Question

The scarred windows of *P. japonica* are also strongly depleted in CG. Is that the same process that removed
TA, or a separate, ordinary CG decay acting on the same silenced DNA?

## Data

| Assembly | Species | Role |
|---|---|---|
| GCA_008632985.1 | *Psammoneis japonica* | the scarred genome |
| GCA_977969985.1 | *Asterionellopsis* sp. RCC1712 | second scarred genome |
| GCA_014885115.2 | *Asterionellopsis glacialis* | diatom with CG-poor regions and no TA scar |
| GCF_000150955.2 | *Phaeodactylum tricornutum* | compact control |
| GCF_000149405.2 | *Thalassiosira pseudonana* | compact control |

## Method

- Non-overlapping 2-kb windows; windows with more than 10% N dropped.
- Observed/expected ratio of each dinucleotide, strand-symmetric: f(XY) / (f(X) f(Y)).
- Scar: TA obs/exp below 0.15, the catalog's definition.
- Repeat-copy pairs: every scarred window was aligned to the whole genome (minimap2, `-x asm20 -k 15`).
  Alignments of at least 500 columns to a region with normal TA (obs/exp at least 0.4) were kept, up to three
  per window. The unscarred copy stands in for the ancestor, and each of its dinucleotides is compared with
  what the scarred copy has, by flanking base. The same was done in *A. glacialis* from CG-poor windows to
  CG-normal ones.

## Results

### Replication of the catalog's numbers

| Quantity | Catalog | Here |
|---|---|---|
| 2-kb windows scarred in *P. japonica* | 36% | 35.8% (16,047 of 44,828) |
| Scarred windows in other diatoms | at most 0.4% | 0.06%, 0%, 0% |
| TA sites changed to TG or CA in scarred repeat copies | 86% (most depleted copies) | 82% (49,841 sites, 1,075 copy pairs) |
| AA control sites changed to AG | 3% | 2.7% |
| Reverse change towards TA | under 1% | 0.4% |

### New observations

1. **A TA site is hit once, never twice.** The A on the top strand changed at 41.4% of TA sites and the A on
   the bottom strand at 41.4%. If the two were independent, both would have changed at 17% of sites. Both
   changed at 0.48%. After one A is changed the other strand no longer reads TA, so this is what a process
   that needs an intact 5'-TA-3' on the strand it attacks would produce.
2. **The base after the A matters.** The A in T-A-C changed in 56% of cases, T-A-T 49%, T-A-G 30%, T-A-A 26%.
   Per site, ATAT lost its TA in 97% of cases and TTAA in 52%. The catalog page does not discuss flanking
   context.
3. **CG is decaying in the scar too, at a lower rate.** CG changed to TG or CA at 25% of sites in scarred
   copies, against 3.4% for C to T outside CG. Window-level CG obs/exp is 0.37 in the scar and 0.89 outside,
   and 69% of scarred windows have CG obs/exp below 0.5.
4. **TA loss does not depend on how much CG the copy has lost.** It is 81% in copies from CG-poor windows and
   82% in copies from CG-retaining windows, while CG loss is 43% and 23% in the same two groups.
5. **CG loss follows the copy's general divergence; TA loss does not.** Across copy pairs, CG loss
   correlates 0.49 with the AA control rate, TA loss 0.23, and TA loss with CG loss 0.26.
6. **CG decay happens in diatoms without any TA scar.** *A. glacialis* has 23% CG-poor windows with normal TA;
   between its CG-poor and CG-normal repeat copies, CG changed at 52% of sites and TA at 8.7%.

### Second scarred genome: *Asterionellopsis* sp. RCC1712 (GCA_977969985.1)

The catalog names this as a second scarred diatom. The same pipeline gives 14.4% scarred 2-kb windows
(catalog: 13 to 17%) and 569 copy pairs.

| Quantity | *P. japonica* | RCC1712 |
|---|---|---|
| TA sites changed to TG or CA | 82% | 72% |
| AA control sites changed to AG | 2.7% | 1.2% |
| Both A's of a TA site changed (expected if independent) | 0.48% (17%) | 0.31% (13%) |
| A changed, by the base after it: C / T / A / G | 56 / 49 / 26 / 30% | 47 / 47 / 33 / 18% |
| TA loss highest and lowest by site | ATAT 97%, TTAA 52% | ATAC 90%, TTAA 49% |
| CG sites changed to TG or CA (C to T outside CG) | 25% (3.4%) | 19% (3.2%) |
| CG obs/exp in scarred windows, elsewhere | 0.37, 0.89 | 0.28, 0.81 |

- **The one-hit rule holds in both genomes.**
- **The flank preference of TA loss is shared.** Across the ten site contexts the two genomes correlate 0.93;
  per strand (16 contexts) 0.60. A pyrimidine after the A is preferred in both. In RCC1712 the AA control
  shows no such preference (1.1 to 1.8% in every context), so there it is not a general property of A to G
  changes.
- **The flank pattern of CG loss is not shared between the two scarred genomes** (correlation −0.30). The
  RCC1712 pattern instead matches the CG-only decay of its scar-free relative *A. glacialis* (0.83).
- **In RCC1712, CG loss rises with TA loss across copy pairs** (correlation 0.58; pairs with under 20% TA loss
  have almost no CG loss). Both also rise with the control rate, so this may only reflect how long a copy
  has been silenced.

### Withdrawn

An earlier version of this file claimed that the flanking-context pattern of CG loss in the scar matches the
CG-only decay of other diatoms (correlation 0.86). That was measured on surviving sites, which mixes mutation
preference with repeat composition. Measured directly on copy pairs, the correlation between *P. japonica* and
*A. glacialis* CG-loss patterns is 0.13 to 0.34. The claim is withdrawn.

## Reading

The TA process behaves the same way in two genera: one hit per TA site, the T before the A required, a
pyrimidine after the A preferred, TTAA least affected. Any proposed enzyme has to meet these constraints.

CG is depleted in the scar of both genomes. Its flank pattern differs between them and, in RCC1712, matches
the ordinary CG decay of a scar-free relative. That favours a separate CG process acting on the same
silenced DNA, but a weaker CG activity of the TA process is not excluded.

## Limits

- Only 1,075 copy pairs qualified, from 16,047 scarred windows. Most scarred DNA has no unscarred copy that
  aligns, so the rates describe a subset.
- The unscarred copy is not the true ancestor. Its own mutations appear as reverse changes (0.4% at TA,
  4.2% at CG) and add noise in both directions.
- Scarred windows were selected for low TA, so the 82% is conditional on that selection, as in the catalog.
- The two A's of a TA site compete, so the per-strand percentages in observation 2 depend on both flanks.
- AA control sites also change more often before a pyrimidine (3 to 7% against about 2%), so part of the
  preference in observation 2 may be a general property of A to G changes in this genome.
- *A. glacialis* contributes 138 copy pairs and 3,678 CG sites, so its ten-context CG pattern is noisy.
- The pattern correlations rest on ten contexts each.
- No methylation data and no read-level mutation spectra were used.
- The catalog entry already notes that second alleles are equally frequent at CG and TA sites in the scar.

## Reproduce

```bash
bash scripts/fetch.sh                      # downloads the four assemblies into data/
cd scripts
python win.py ../win.npz ../data/*.zip     # per-window counts
python m3.py ../win.npz                    # results/m3_catalog_definition.txt
python ana.py ../win.npz                   # results/windows.txt
python crosstab.py ../win.npz              # results/crosstab.txt
python prep.py ../data/GCA_008632985.1.zip ../data/pj ta
python prep.py ../data/GCA_014885115.2.zip ../data/ag cg
# for g in pj, ag:  minimap2 -x asm20 -k 15 -c --cs -N 30 -p 0.2 data/$g.fa data/$g.q.fa | gzip > data/$g.paf.gz
python pairs.py ../data/pj ta ../pj.pairs.npz
python pairs.py ../data/ag cg ../ag.pairs.npz
python pairana.py ../pj.pairs.npz ../ag.pairs.npz   # results/m4_pairs.txt
python motif.py ../pj.pairs.npz                     # results/m4_motif.txt
# RCC1712: download GCA_977969985.1 the same way, then win.py, m3.py, prep.py (mode ta), minimap2, pairs.py,
# pairana.py and motif.py as above               # results/m5_rcc1712_*.txt
```

`ctx.py` and `ctxana.py` produce `results/context.txt`, the survivor-context analysis behind the withdrawn claim.

Requires Python 3, numpy and minimap2.
