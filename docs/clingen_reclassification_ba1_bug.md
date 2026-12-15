# BA1 never counted in the ClinGen reclassification

`src/recalculate_clingen_classification.py` strips functional-assay evidence
(PS3, BS3, PP3, BP4 and their strength variants) from each ClinGen Evidence
Repository (erepo) record and recomputes the ACMG/AMP classification from the
evidence that remains. The result is `Updated_Classification_ClinGen_repo`,
the column that defines the ClinGen control set. A spelling mismatch inside
the script means the BA1 criterion (stand-alone benign, from population allele
frequency) has never had any effect on that recomputed classification.

This note records the bug, how it got into the pipeline, its effect on the
data, and the fix.

## The bug

Two parts of the script spell the same strength label differently:

- The evidence-code table maps `BA1` to `"Benign_Standalone"` (capital `S`):
  [`recalculate_clingen_classification.py:110`](../src/recalculate_clingen_classification.py#L110).
- `classify_acmg` counts stand-alone benign evidence with
  `strengths.count("Benign_standalone")` (lowercase `s`):
  [`recalculate_clingen_classification.py:203`](../src/recalculate_clingen_classification.py#L203).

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
   counts as benign-standalone") and into a test that enforces it
   (`test_classify_acmg_ba1_never_counts_as_standalone` in
   [`tests/test_recalculate_clingen_classification.py:34`](../tests/test_recalculate_clingen_classification.py#L34)).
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

## What has to be rerun

Changing `Updated_Classification_ClinGen_repo` changes the ClinGen control
set. Everything that reads that column has to be regenerated:

- `src/build_variant_reclassification_dataset.py`
- `src/ablation_variant_reclassification.py`
- `src/mave_dataset_stats.py` (control concordance tables)
- `notebooks/figures/figure_5_6/Figure5_6.Rmd`
- `notebooks/figures/extended_data_figure_3_5_6_8_9/Extended_data_figures.Rmd`
  and `Extended_data_figures_gene_specific.Rmd`

The methods section, or the response to reviewers, should say that the error
came from the original analysis and has been corrected, and should report how
the ClinGen control set changed.

## Related problems

`classify_acmg` came from the same notebook, and it departs from the
published ACMG/AMP combining rules (Richards et al. 2015, Table 5) in other
ways too. These are fixed in a separate commit that follows the BA1 fix.
Both should land before the downstream analyses are rerun, so they only
have to be rerun once.

### Combining rules

- **No "≥2 benign supporting → Likely Benign" rule.**
- **1 Strong + 2 Moderate is called Pathogenic.** The published rule makes
  it Likely Pathogenic. (Pathogenic needs 1 Strong plus ≥3 Moderate, or
  2 Moderate + ≥2 Supporting, or 1 Moderate + ≥4 Supporting.)
- **Missing pathogenic combinations:** PVS1 + PM + PP (Pathogenic),
  PVS1 + ≥2 PP (Pathogenic), PS + ≥2 PP (Likely Pathogenic) and PM + ≥4 PP
  (Likely Pathogenic).
- **`Benign_Very_Strong` counts toward nothing.** The table maps
  `BS*_Very`/`BP*_Very` to it, but `classify_acmg` never counts it.

### Conflict handling

The pathogenic rules are checked first, and the function returns on the
first match. So a variant with enough evidence on both sides is called
pathogenic. Under the published guidelines, conflicting benign and
pathogenic evidence gives VUS.

### Unrecognized code spellings

Three code spellings in the current erepo data are not in the lookup table.
`ACMG_EVIDENCE_CODES.get()` returns `None` for them, so they are silently
dropped:

| Code as written | Rows | Variants |
|---|---|---|
| `PS4_Very Strong` | 6 | 1 |
| `BP5_Stand` | 3 | 1 |
| `PM5 ; PM2` | 1 | 1 |

These should be normalized (or mapped explicitly), and the script should
fail on any code it doesn't recognize instead of ignoring it.

### Rough size of these changes

A quick comparison against an implementation of the published rules, on
unique erepo variants and looking only at the first DNA candidate per
variant, found that about 80 current VUS would get a classification
(roughly 25 Benign, 5 Likely Benign, 39 Likely Pathogenic, 11 Pathogenic).
It also found 37 swaps between Pathogenic and Likely Pathogenic and 4
changes from Likely Benign to Benign. These numbers are only a rough guide.
They should be recomputed properly once the classifier is fixed.

## Pooling evidence across expert-panel records

When more than one erepo record matches the same DNA candidate,
`annotate_erepo.py` joins them with `" | "`, and `codes_in_segment` combines
their codes before classifying. In principle this can count a criterion
twice, or mix criteria that different expert panels applied to different
diseases.

In the current data it affects **no variants**. No row in the dataset has
more than one erepo record: neither `Applied Evidence Codes
(Met)_ClinGen_repo` nor `Uuid_ClinGen_repo` contains `" | "` anywhere.

To keep this from happening in a future release, the script should either
classify each record separately and report whether they agree, or fail
loudly when one candidate has more than one record with different evidence.
