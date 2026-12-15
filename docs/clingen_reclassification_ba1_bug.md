# BA1 never counted in the ClinGen reclassification

`src/recalculate_clingen_classification.py` strips functional-assay evidence
(PS3, BS3, PP3, BP4 and their strength variants) from each ClinGen Evidence
Repository (erepo) record and recomputes the ACMG/AMP classification from the
evidence that remains. The result is `Updated_Classification_ClinGen_repo`,
the column that defines the ClinGen control set. Because of a spelling
mismatch inside the script, the BA1 criterion (stand-alone benign, from
population allele frequency) never had any effect on that recomputed
classification.

This note records the bug, how it got into the pipeline, its effect on the
data, and the fix. It also covers the other ways the same classifier departed
from the published ACMG/AMP combining rules, which were fixed in a second
commit (see "Related problems" below).

## The bug

Before the fix (as of `db487aa`), two parts of
`src/recalculate_clingen_classification.py` spelled the same strength label
differently:

- The evidence-code table mapped `BA1` to `"Benign_Standalone"` (capital
  `S`), at line 110.
- `classify_acmg` counted stand-alone benign evidence with
  `strengths.count("Benign_standalone")` (lowercase `s`), at line 203.

Python string comparison is case-sensitive, so the count was always 0 and the
rule "any BA1 → Benign" never fired. BA1 is not functional evidence, so it was
never stripped, but once it was left in it counted toward nothing. As a result:

- A variant ClinGen called Benign on BA1 alone was recomputed as **VUS**.
- A variant with BA1 plus one strong and one supporting benign criterion was
  recomputed as **Likely Benign**.

## Effect on the data

Measured before the fix on `data/output/maves/integrated_variant_effect_dataset.tsv.gz`
(1,326,110 rows), comparing the current classifier with a corrected one:

| | Rows | Unique variants |
|---|---|---|
| Carry BA1 in `Applied Evidence Codes (Met)_ClinGen_repo` | 114 | 32 |
| Recomputed class changes with the fix | 110 | 30 |
| VUS → Benign | 103 | |
| Likely Benign → Benign | 7 | |

Unique variants were counted by ClinGen Allele Registry ID. Counting by
`hgvs_c`, ClinVar Variation ID or erepo `Uuid` gives the same 32.

For all 110 changed rows, ClinGen's own `Assertion_ClinGen_repo` is
**Benign**, so the fix brings the recomputed classification into line with
the expert call. These are the variants that are most clearly benign by
population frequency. The bug either dropped them from the benign ClinGen
controls (as VUS) or moved them to Likely Benign.

## History

1. **2026-02-11, `d4d7770` ("manuscript push").** The bug was already in the
   original analysis notebook,
   `Analysis/Integrated_variant_effect_dataset_pipeline.ipynb`. Its
   `acmg_evidence_codes` table has `"BA1": "Benign_Standalone"`, while its
   `classify_acmg` checks `== 'Benign_standalone'`. The two use different
   quote styles, which suggests they were typed separately. This notebook
   produced the classifications used in the manuscript, so the **published
   results contain the bug**.
2. **2026-08-05, `2a98387`.** `filter_and_recalculate` and `classify_acmg`
   were ported from the notebook into
   `src/recalculate_clingen_classification.py` as a pipeline step. The
   mismatch was noticed during the port and kept on purpose, so that the
   script would reproduce the published classifications. The decision was
   written into the `classify_acmg` docstring, into
   `docs/recalculate_clingen_classification.md` ("A ported quirk: BA1 never
   counts as benign-standalone") and into a test that enforced it
   (`test_classify_acmg_ba1_never_counts_as_standalone` in
   `tests/test_recalculate_clingen_classification.py`).
3. **2026-08-12, `e288556`.** The archived notebook was removed from the
   tree. Since then the ported script, bug included, has been the only
   implementation.

Matching the published output was the right goal while checking that the
port was faithful. It is not a reason to keep a known error, and the bug has
since been raised in peer review.

## Fix

- `classify_acmg` now counts `"Benign_Standalone"`, matching the table.
- The test that enforced the bug is replaced by
  `test_classify_acmg_ba1_is_standalone_benign`, which requires
  `classify_acmg(["BA1"]) == "Benign"`.
- The "preserved for parity" wording is gone from the `classify_acmg`
  docstring, and the "ported quirk" section of
  `docs/recalculate_clingen_classification.md` now points to this note.

This fix keeps the existing rule order: pathogenic rules are still checked
before the BA1 rule. That makes no difference to any of the 110 rows above.
See "Conflict handling" below.

## Related problems, fixed in a second commit

`classify_acmg` came from the same notebook, and it departed from the
published ACMG/AMP combining rules (Richards et al. 2015, Table 5) in other
ways too. These were fixed in a separate commit that follows the BA1 fix.
The script now implements Table 5 directly.

### Combining rules

The notebook's rules:

- had **no "≥2 benign supporting → Likely Benign" rule**;
- called **1 Strong + 2 Moderate Pathogenic**, where the published rule
  makes it Likely Pathogenic (Pathogenic needs 1 Strong plus ≥3 Moderate,
  or 2 Moderate + ≥2 Supporting, or 1 Moderate + ≥4 Supporting);
- were **missing four combinations**: PVS1 + PM + PP (Pathogenic),
  PVS1 + ≥2 PP (Pathogenic), PS + ≥2 PP (Likely Pathogenic) and PM + ≥4 PP
  (Likely Pathogenic);
- **counted `Benign_Very_Strong` toward nothing**, though the table mapped
  `BS*_Very`/`BP*_Very` to it.

Richards has no very strong or moderate benign strength, but ClinGen expert
panels use both. The new classifier treats very strong benign evidence as
stand-alone (Benign). It counts moderate benign evidence like supporting
evidence, so it can reach Likely Benign but never upgrades a call to Benign.
Two very strong pathogenic criteria (e.g. PVS1 + PS4_Very) are Pathogenic.
No current record uses moderate benign evidence.

### Conflict handling

The notebook checked the pathogenic rules first and returned on the first
match, so a variant with enough evidence on both sides was called
pathogenic. Now the pathogenic and benign evidence are each classified on
their own. If both reach a classification, the evidence is contradictory
and the result is VUS. No current record meets this condition.

### Evidence-code parsing

The notebook looked codes up in a fixed table, and `.get()` returned `None`
for any code not in it, so unrecognized codes were silently dropped. Three
spellings in the current data were affected:

| Code as written | Rows | Variants | What it is |
|---|---|---|---|
| `PS4_Very Strong` | 6 | 1 | `PS4_Very` with the suffix spelled out |
| `BP5_Stand` | 3 | 1 | BP5 at very strong; the record's summary (CA025261, ENIGMA VCEP) says "BP5_Very strong met" |
| `PM5 ; PM2` | 1 | 1 | Not a code: two erepo records joined together (see "Pooling" below) |

The classifier now parses each code into its criterion and an optional
strength suffix (`Supporting`, `Moderate`, `Strong`, `Very`,
`Very Strong`). `BP5_Stand` is mapped explicitly to `BP5_Very`. The script
stops with an error on any code it can't parse, or on a criterion applied
twice in one record, instead of ignoring it.

Functional evidence is now stripped by criterion (PS3, BS3, PP3, BP4) at
any strength, rather than by matching a fixed list of spellings. This
changes nothing in the current data.

### Pooling evidence across erepo records

When more than one erepo record matches the same DNA candidate,
`annotate_erepo.py` joins them with `" | "`. Its pipe-sanitizing step then
rewrites that separator to `" ; "`, so in the final column the records
appear as `"... ; ..."`. The old code only split on `" | "`. It therefore
never separated records: their codes were pooled into one list, and the
code on either side of `" ; "` became a single unrecognized code.

An earlier check of this question searched only for `" | "` and concluded
that no variant was affected. That was wrong. One variant is affected:
CA21112664 (KCNQ4 c.825G>C, Hearing Loss VCEP), which has two records with
evidence `PM2_Supporting,PM1,PP3,PM5` and `PM2,PM1,PP3,PM5`. Pooled, PM1
and PM5 each counted twice and `PM5 ; PM2` was dropped, giving four
moderate criteria and Likely Pathogenic.

Each record is now classified separately. If all of a candidate's records
agree, that is the classification; if they disagree, it is VUS. The script
reports how many candidates had more than one record and how many of those
disagreed. Classified separately, CA21112664's records give VUS
(PM2_Supporting + PM1 + PM5 is 2 moderate + 1 supporting) and Likely
Pathogenic (3 moderate). They disagree, so the candidate is now VUS.

### Effect on the data

Measured on the same dataset, comparing the classifier after the BA1 fix
with the classifier after this commit:

| Change | Candidate rows | Unique variants |
|---|---|---|
| VUS → Likely Pathogenic | 136 | 43 |
| Pathogenic → Likely Pathogenic | 80 | 26 |
| Likely Pathogenic → Pathogenic | 38 | 19 |
| VUS → Pathogenic | 37 | 12 |
| VUS → Likely Benign | 11 | 6 |
| VUS → Benign | 3 | 1 |
| Likely Pathogenic → VUS | 1 | 1 |
| **Total** | **306** | **108** |

Of the 108 changed variants, 69 now match ClinGen's own assertion, against
25 before. Across all candidates with an erepo record, the recomputed class
matches ClinGen's assertion for 2,452 candidate rows, against 2,402 before.
The rest differ mostly because functional evidence has been removed, which
is the purpose of the step.

## What has to be rerun

Both commits change `Updated_Classification_ClinGen_repo` and therefore the
ClinGen control set. Everything that reads that column has to be
regenerated:

- `src/build_variant_reclassification_dataset.py`
- `src/ablation_variant_reclassification.py`
- `src/mave_dataset_stats.py` (control concordance tables)
- `notebooks/figures/figure_5_6/Figure5_6.Rmd`
- `notebooks/figures/extended_data_figure_3_5_6_8_9/Extended_data_figures.Rmd`
  and `Extended_data_figures_gene_specific.Rmd`

The methods section, or the response to reviewers, should say that these
errors came from the original analysis and have been corrected, that
evidence is now combined with the Richards et al. 2015 rules, and how the
ClinGen control set changed.
