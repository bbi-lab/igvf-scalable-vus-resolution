# Why the `ClinGen_Repo_*_GeneSpecific` sheets are smaller than the ClinGen control set

`mave_dataset_stats.py`'s "ClinGen Evidence Repository control set (evidence
removed & reclassified)" section reports (run of 2026-12-20, with step 18 at
`--method points --require-determinate-assertion`):

```
Retained a determinate classification: 533 of 758 (70.3%) distinct DNA variants across 12 genes
Post filtering (excluding each predictor's own training variants and deduplicating
amino-acid-resolution variants to a representative DNA variant), retained for analysis:
  REVEL: 510 variants across 12 genes
  AlphaMissense: 521 variants across 12 genes
  MutPred2: 219 variants across 10 genes
```

AlphaMissense has no training-variant exclusion, so it is tempting to read
521 as "533 minus 12 variants AlphaMissense couldn't score". That is wrong:
all 12 are duplicates of a protein change that the sheet already holds under
another DNA variant. This note explains each sheet's gap from the 533,
confirmed by diffing the variant sets (genomic coordinates) against the
sheets in `Supplementary_Data_5.xlsx`.

## Every sheet is a subset of the 533

| Sheet | Variants | Not in the sheet | In the sheet but not in the 533 | Training variants | Amino-acid duplicates | Lost to the predictor's representative pick |
|---|---|---|---|---|---|---|
| `ClinGen_Repo_REVEL_GeneSpecific` | 510 | 23 | 0 | 8 | 11 | 4 |
| `ClinGen_Repo_AM_GeneSpecific` | 521 | 12 | 0 | 0 | 12 | 0 |
| `ClinGen_Repo_MP2_GeneSpecific` | 219 | 314 | 0 | 311 | 3 | 0 |

Of the 533, 490 are amino-acid-resolution rows (`nucleotide_or_aa == "aa"`,
from protein-level assays) and 43 are nucleotide-resolution rows. Every
variant lost to deduplication is an amino-acid-resolution row.

## Cause 1: training variants (REVEL, MutPred2)

Each predictor's sheet excludes the variants used to train that predictor
(`REVEL_train`, `MP2_train`). This removes 8 variants for REVEL and 311 for
MutPred2, whose training set covers most of the ClinGen-classified variants.
AlphaMissense has no such exclusion.

## Cause 2: one representative DNA variant per amino-acid change

A protein-level measurement applies to every single-nucleotide change that
produces the same amino-acid substitution, so the checkpoint carries one row
per candidate DNA variant. When ClinGen classified more than one of them,
each enters the 533, which counts distinct DNA variants
(`distinct_dna_variants`, a plain genomic-coordinate dedup).

`Variant_Classification_analysis.ipynb` keeps one representative per
`(Gene, aa_pos, aa_ref, aa_alt)` group instead. Before the amino-acid dedup
(`aa_dedup_or_mark`, `src/lib/dedup.py`), each predictor's branch keeps only
rows tagged both `VariantNotes == "max_fxn_pts"` (the strongest functional
evidence in the group) and `GeneSpecific_<predictor>_max == "max_pred_pts"`
(the greatest absolute `Points_<predictor>_GeneSpecific_GenomeWide` in the
group). The predictor tag is computed separately for each predictor, so the
same protein change can be represented by different DNA variants in the
REVEL, AlphaMissense and MutPred2 sheets.

This plays out in two ways:

- **Duplicate of a represented protein change** (REVEL 11, AlphaMissense 12,
  MutPred2 3). Another ClinGen-classified DNA variant for the same protein
  change won the pick and is in the sheet, so the protein change is counted
  once. The 12 for AlphaMissense are GCK 7 (e.g. p.Gly261Arg, p.Met210Ile),
  LDLR 3 (e.g. p.Trp443Cys) and F9 2 (p.Arg46Ser, p.Thr194=).
- **Protein change lost altogether** (REVEL 4). A DNA variant that ClinGen
  didn't classify, or a training variant that is removed afterwards, has
  more predictor points than the ClinGen-classified one and wins the pick,
  so the ClinGen-classified variant never reaches the sheet:

  | Protein change | ClinGen-classified variant (REVEL) | Winner of the REVEL pick |
  |---|---|---|
  | GCK p.Met57Ile | c.171G>T (0.987) | c.171G>A (0.988), a REVEL training variant |
  | GCK p.Ser54Arg | c.162T>G (0.713) | c.160A>C (0.779), not in ClinGen |
  | GCK p.Thr255Ser | c.764C>G (0.714) | c.763A>T (0.791), not in ClinGen |
  | LDLR p.Phe655Leu | c.1965C>G (0.661) | c.1963T>C (0.785), not in ClinGen |

## Former cause: ClinGen VUS entering the sheets (resolved)

Before step 18 ran with `--require-determinate-assertion`, the sheets could
also contain variants that are not in the script's count. The notebook's
`ClinGen_Repo` population gate is `Updated_Classification_ClinGen_repo`
non-null and not `VUS`, which never checked ClinGen's original assertion.
Removing a conflicting functional or predictor code could make a ClinGen
VUS determinate (e.g. LDLR p.His656Asn, VHL p.Leu188Val), so it became a
control. Under the Richards et al. 2015 rules that was 8 controls, against a
script baseline that required a determinate original assertion.

`--require-determinate-assertion` now keeps any candidate with a ClinGen VUS
assertion as VUS in `Updated_Classification_ClinGen_repo` itself, so the
notebook's gate and the script's baseline select the same variants (0 of the
533 were originally VUS), and no sheet holds a variant outside the 533. See
`docs/clingen_control_recalculation.md`.

## Takeaway

The 533 counts distinct ClinGen-classified DNA variants; each sheet counts
the distinct protein changes (for protein-level assays) or DNA variants (for
nucleotide-level assays) that one predictor can be evaluated on. The gap
comes from training-variant exclusion and per-predictor amino-acid
deduplication only; no variant is dropped for lacking a predictor score.

For the manuscript, "post filtering" should name both steps, e.g. "after
excluding each predictor's training variants and keeping one representative
nucleotide variant per amino-acid change for protein-level assays".

See `docs/variant_classification.md`'s "Deduplication strategy" section for
the general mechanics (`aa_dedup_or_mark`, `catch_mis_2`, `src/lib/dedup.py`).
