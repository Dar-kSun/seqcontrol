# The ClinVar nuclear missense bench

A fixed set of 61,116 labelled missense variants, committed to this repo, for
auditing several predictors on the same rows.

Built by `seqcontrol/data/bench.py` from the ClinVar GRCh38 release pinned in
[`data/MANIFEST.md`](../data/MANIFEST.md), which also records the file's
SHA-256 and every count below.

## Why a fixed set

`seqcontrol audit` asks how much of a predictor's discrimination a score that
knows only the gene would also reach ([gene-identity
leakage](gene-identity-leakage.md)). Asking that of several predictors only
means something if they are scored on the *same* variants. An AUROC on one
paper's chosen set is not comparable with an AUROC on another's: the sets differ
in how many genes they span, how the labels are balanced within each gene, and
how many of the easy cases they keep — and gene-identity leakage in particular
is a property of the *set* as much as of the predictor.

Missense substitutions on the nuclear chromosomes are the choice because that is
where third-party predictors overlap. Most of them score only missense changes,
and most publish nothing for chrM. This repo's own mtDNA sets stay the place
where a model is run from sequence; this set is for auditing scores that already
exist.

## What is in it

| | Count |
|---|---|
| Variants | 61,116 |
| Pathogenic | 23,037 |
| Benign | 38,079 |
| Genes | 6,836 |
| Label-discordant within-gene pairs | 362,997 |

For comparison, this repo's mtDNA tRNA set has 67 variants and 45 within-gene
pairs, which is why it cannot answer the within-gene question at all.

Most genes hold variants of one class only, and those contribute no within-gene
pairs. Restricted to genes holding at least *k* of each class:

| Minimum per class | Genes | Variants | Within-gene pairs |
|---|---|---|---|
| 1 | 1,776 | 40,033 | 362,997 |
| 3 | 795 | 29,158 | 350,041 |
| 5 | 442 | 23,104 | 333,447 |
| 10 | 160 | 14,129 | 283,852 |

Both are worth reporting. The whole set is what a predictor is usually judged
on, so it is where leakage should be measured. The balanced subsets are where
the within-gene comparison has power: at *k* = 5, 38% of the variants carry 92%
of the pairs.

## Selection rules

Applied to every row of the ClinVar VCF, in this order. The counts are from the
pinned release:

| Step | Variants |
|---|---|
| Missense substitutions read | 2,559,444 |
| Dropped: under 2 review stars | 2,194,582 |
| Dropped: not classified pathogenic or benign | 296,677 |
| Dropped: no single gene | 7,069 |
| Dropped: not a single-base substitution | 9,142 |
| Dropped: coordinate duplicate | 0 |
| Dropped: labelled both ways | 0 |
| Dropped: mitochondrial | 3,131 |
| Dropped: unplaced or alternate contig | 51 |

1. **Chromosomes 1–22, X and Y.** chrM is excluded because it is the other set,
   and the unplaced and alternate contigs (`NT_...`, `NW_...`) because a variant
   there has no stable coordinate for a predictor to have scored.
2. **Missense single-base substitutions.** `MC` names `missense_variant`, and
   one A/C/G/T base replaces another.
3. **Pathogenic or benign, at two or more review stars.** The same vocabulary
   and star rule as the mtDNA benign labels, in `seqcontrol/data/clinvar.py`:
   `Pathogenic`, `Likely_pathogenic`, `Pathogenic/Likely_pathogenic` against
   `Benign`, `Likely_benign`, `Benign/Likely_benign`, with a review status of
   multiple submitters with no conflicts, expert panel, or practice guideline.
   Uncertain, conflicting and qualified classifications (`Pathogenic|other`,
   `Likely_pathogenic,_low_penetrance`) are dropped: the match is exact.
4. **One gene.** `GENEINFO` must name exactly one. A variant in overlapping
   genes is dropped, because the gene-identity analysis needs each variant to
   belong to one gene.
5. **One row per coordinate.** If ClinVar lists the same substitution twice and
   the two disagree on the label, both go.

## Using it

The file is `data/bench/clinvar_missense_2star_GRCh38.csv`, with the columns
`variant, chrom, pos, ref, alt, gene, label, clnsig, allele_id`. Add a `score`
column — higher meaning more likely pathogenic, or pass `--direction` — and
audit it:

```bash
seqcontrol bench                                    # what is in the set
seqcontrol bench --min-per-class 5 --out balanced.csv
seqcontrol bench --genes my_predictor_coverage.txt --out covered.csv

seqcontrol audit scored.csv \
    --predictor "<name, version, and where the scores came from>" \
    --variant-set "ClinVar nuclear missense bench, 2+ stars (61,116 variants)"
```

Score the whole file where you can. If a predictor covers only part of it, say
which part and how many rows survived: `audit` prints the rows it had to skip,
and a smaller intersection is a different set, not the same set measured worse.
To compare predictors, intersect them all down to the rows every one of them
scores, and audit each on that intersection.

Rebuilding: bump `CLINVAR_RELEASE` in `seqcontrol/config.py` and run
`python scripts/fetch_data.py`, which rewrites the CSV and its checksum in the
manifest. A newer release is a different set — every audit on it has to be
re-run, and the release has to be named next to the numbers.

## Limitations

- **ClinVar labels are not independent of the predictors being audited.** Many
  missense predictors are trained on ClinVar, or on features derived from the
  same literature, and some of their training variants are certainly in this
  file. That inflates AUROC in a way this set cannot detect — the circularity
  problem described by Grimm et al. (2015). An audit of a predictor on this
  bench measures gene-identity leakage *given* that circularity; it is not an
  unbiased estimate of the predictor's accuracy, and this repo does not claim it
  is. Where a predictor's training set is known, say so beside its numbers.
- **The reference base is taken on ClinVar's authority.** The mtDNA loader
  checks every `ref` against the chromosome sequence; that check needs the 3 GB
  nuclear reference and is not done here.
- **Gene coverage follows clinical testing, not biology.** Two or more review
  stars means a gene somebody runs a diagnostic panel on. BRCA1, BRCA2, TP53,
  FBN1 and LDLR are heavily represented; most of the genome is absent.
- **Class balance within a gene is wildly uneven.** PAH has 396 pathogenic
  variants and 1 benign; KMT2D has 23 pathogenic and 256 benign. A gene-only
  score does well on a set like this, which is the whole reason to measure
  leakage, but it also means per-gene estimates are fragile.
- **Benign missense variants are mostly common polymorphisms.** A predictor may
  be scoring how familiar an allele looks rather than what it does. The mtDNA
  entry in [`findings.md`](findings.md) checks this for Evo 2 against allele
  frequency; no such check is done here.
- **Missense only.** Nothing here says anything about non-coding, splice-site,
  frameshift or structural variants, and nothing about mtDNA.
- **One release.** The composition of ClinVar changes every month, mostly by
  reclassifying uncertain variants. Numbers from different releases are not
  comparable.
