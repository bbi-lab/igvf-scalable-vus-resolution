# ClinGen control recalculation: changes to the method

`src/recalculate_clingen_classification.py` (step 18 of the
variant-annotation pipeline) removes functional-assay (PS3, BS3) and
computational predictor (PP3, BP4) evidence, at any strength, from each
ClinGen Evidence Repository (erepo) record. It then recomputes the ACMG/AMP
classification from the evidence that remains. The result,
`Updated_Classification_ClinGen_repo`, defines the ClinGen control set:
variants that keep a determinate class (Pathogenic, Likely Pathogenic,
Likely Benign or Benign) are controls. Removing the functional and predictor
evidence keeps the controls independent of the assay and predictor evidence
they are used to test.

This note records how the recalculation has changed since the published
analysis, and why:

1. The original method followed the ACMG/AMP combining rules of Richards et
   al. 2015, but a bug meant the BA1 criterion never counted.
2. After the BA1 fix, further changes brought the classifier into line with
   Richards' rules.
3. We then decided to combine evidence with the point system of Tavtigian et
   al. 2020 instead.
4. We also decided that only variants ClinGen itself classified as
   determinate can be controls.

The method adopted for the revised data is the point system limited to
ClinGen-determinate variants (`--method points
--require-determinate-assertion`), which step 18 of
`scripts/variant_annotation_pipeline.sh` now uses.

## Effect of each method

Each row comes from a rebuild of the Stage 2 analysis notebooks and the
summary statistics (`src/mave_dataset_stats.py`) in which only
`Updated_Classification_ClinGen_repo` was recomputed, on the same
integrated dataset, so the differences come from the method alone. Rows 1
and 2 use the script as it was at `99895cc` and `3b7196e`; rows 3 to 6 use
the current script with the options named below. Row 1 reproduces the v2
results exactly, and row 3 reproduces the current outputs in `data/output/`.

| Row | Method | Options |
|---|---|---|
| 1 | Richards, with the BA1 bug (pipeline v1 and v2) | script at `99895cc` |
| 2 | Richards, BA1 fixed | script at `3b7196e` |
| 3 | Richards, BA1 fixed and aligned with Table 5 | `--method richards` |
| 4 | As 3, limited to ClinGen-determinate variants | `--method richards --require-determinate-assertion` |
| 5 | Points | `--method points` |
| 6 | Points, limited to ClinGen-determinate variants (adopted) | `--method points --require-determinate-assertion` |

"ClinGen VUS" counts controls whose erepo assertion is Uncertain
Significance. A discordant control is one where our evidence and the
recalculated ClinGen class point in opposite directions (PLP against BLB).

Control population (distinct DNA variants; the per-predictor columns count the `ClinGen_Repo_*` sheets of Supplementary Data 5):

| Method | Controls | PLP | BLB | ClinGen VUS | REVEL | AlphaMissense | MutPred2 |
|---|---|---|---|---|---|---|---|
| 1. Richards, with the BA1 bug (pipeline v1 and v2) | 405 | 380 | 25 | 5 | 388 | 395 | 121 |
| 2. Richards, BA1 fixed | 432 | 380 | 52 | 5 | 415 | 422 | 140 |
| 3. Richards, BA1 fixed and aligned with Table 5 | 480 | 423 | 57 | 8 | 459 | 469 | 172 |
| 4. As 3, ClinGen-determinate only | 472 | 417 | 55 | 0 | 451 | 461 | 169 |
| 5. Points | 547 | 430 | 117 | 14 | 523 | 535 | 230 |
| **6. Points, ClinGen-determinate only (adopted)** | **533** | **427** | **106** | **0** | **510** | **521** | **219** |

Discordant controls, all variants (GS: ExCALIBR/OddsPath + gene-specific predictor; univ.: OddsPath + universal predictor):

| Method | OddsPath alone | + REVEL GS | + AM GS | + MP2 GS | + REVEL univ. | + AM univ. | + MP2 univ. |
|---|---|---|---|---|---|---|---|
| 1. Richards, with the BA1 bug (pipeline v1 and v2) | 26/388 (6.7%) | 8/388 (2.1%) | 44/395 (11.1%) | 3/121 (2.5%) | 4/286 (1.4%) | 17/292 (5.8%) | 8/97 (8.2%) |
| 2. Richards, BA1 fixed | 26/415 (6.3%) | 8/415 (1.9%) | 44/422 (10.4%) | 3/140 (2.1%) | 4/309 (1.3%) | 17/315 (5.4%) | 8/113 (7.1%) |
| 3. Richards, BA1 fixed and aligned with Table 5 | 33/459 (7.2%) | 12/459 (2.6%) | 47/469 (10.0%) | 6/172 (3.5%) | 5/351 (1.4%) | 20/360 (5.6%) | 10/143 (7.0%) |
| 4. As 3, ClinGen-determinate only | 28/451 (6.2%) | 10/451 (2.2%) | 44/461 (9.5%) | 4/169 (2.4%) | 3/344 (0.9%) | 17/353 (4.8%) | 8/140 (5.7%) |
| 5. Points | 32/523 (6.1%) | 12/523 (2.3%) | 46/535 (8.6%) | 6/230 (2.6%) | 6/411 (1.5%) | 18/420 (4.3%) | 10/196 (5.1%) |
| **6. Points, ClinGen-determinate only (adopted)** | **29/510 (5.7%)** | **10/510 (2.0%)** | **43/521 (8.3%)** | **4/219 (1.8%)** | **3/399 (0.8%)** | **16/408 (3.9%)** | **8/185 (4.3%)** |

Discordant controls, missense only (GS: ExCALIBR/OddsPath + gene-specific predictor; univ.: OddsPath + universal predictor):

| Method | OddsPath alone | + REVEL GS | + AM GS | + MP2 GS | + REVEL univ. | + AM univ. | + MP2 univ. |
|---|---|---|---|---|---|---|---|
| 1. Richards, with the BA1 bug (pipeline v1 and v2) | 25/344 (7.3%) | 6/344 (1.7%) | 42/351 (12.0%) | 1/77 (1.3%) | 3/257 (1.2%) | 16/263 (6.1%) | 7/68 (10.3%) |
| 2. Richards, BA1 fixed | 25/361 (6.9%) | 6/361 (1.7%) | 42/368 (11.4%) | 1/86 (1.2%) | 3/272 (1.1%) | 16/278 (5.8%) | 7/76 (9.2%) |
| 3. Richards, BA1 fixed and aligned with Table 5 | 32/397 (8.1%) | 10/397 (2.5%) | 45/407 (11.1%) | 4/110 (3.6%) | 4/308 (1.3%) | 19/317 (6.0%) | 9/100 (9.0%) |
| 4. As 3, ClinGen-determinate only | 27/389 (6.9%) | 8/389 (2.1%) | 42/399 (10.5%) | 2/107 (1.9%) | 2/301 (0.7%) | 16/310 (5.2%) | 7/97 (7.2%) |
| 5. Points | 31/439 (7.1%) | 10/439 (2.3%) | 44/451 (9.8%) | 4/146 (2.7%) | 5/348 (1.4%) | 17/357 (4.8%) | 9/133 (6.8%) |
| **6. Points, ClinGen-determinate only (adopted)** | **28/426 (6.6%)** | **8/426 (1.9%)** | **41/437 (9.4%)** | **2/135 (1.5%)** | **2/336 (0.6%)** | **15/345 (4.3%)** | **7/122 (5.7%)** |

Sensitivity and specificity against the ClinGen controls, gene-specific predictors, all variants (Figure 5f):

| Method | REVEL sens. | REVEL spec. | AM sens. | AM spec. | MP2 sens. | MP2 spec. |
|---|---|---|---|---|---|---|
| 1. Richards, with the BA1 bug (pipeline v1 and v2) | 0.95 (153/161) | 1.00 (15/15) | 0.74 (123/167) | 1.00 (22/22) | 0.92 (34/37) | 1.00 (14/14) |
| 2. Richards, BA1 fixed | 0.95 (153/161) | 1.00 (39/39) | 0.74 (123/167) | 1.00 (49/49) | 0.92 (34/37) | 1.00 (33/33) |
| 3. Richards, BA1 fixed and aligned with Table 5 | 0.93 (167/179) | 1.00 (41/41) | 0.75 (139/186) | 1.00 (51/51) | 0.87 (41/47) | 1.00 (35/35) |
| 4. As 3, ClinGen-determinate only | 0.94 (167/177) | 1.00 (41/41) | 0.76 (139/183) | 1.00 (51/51) | 0.91 (41/45) | 1.00 (35/35) |
| 5. Points | 0.93 (170/182) | 1.00 (90/90) | 0.76 (143/189) | 1.00 (104/104) | 0.88 (44/50) | 1.00 (78/78) |
| **6. Points, ClinGen-determinate only (adopted)** | **0.94 (170/180)** | **1.00 (86/86)** | **0.77 (143/186)** | **1.00 (99/99)** | **0.92 (44/48)** | **1.00 (74/74)** |

In short:

- **BA1 fix (1 → 2):** adds 27 benign controls and no discordant ones.
- **Richards alignment (2 → 3):** adds 48 controls, mostly pathogenic, and a
  few discordant ones.
- **ClinGen-determinate only (3 → 4, 5 → 6):** removes the 8 or 14 controls
  ClinGen called VUS. Several of them were discordant, so discordance falls
  in every row.
- **Points (3 → 5, 4 → 6):** nearly doubles the benign controls. Almost
  all the new controls are concordant or left VUS by our evidence, so
  discordance counts stay within one of their Richards values and the rates
  fall or hold. Specificity, still 1.00 with gene-specific predictors, is
  tested on about twice as many benign variants.


## 1. The original method and the BA1 bug

The published analysis computed the recalculated classification in the
notebook `Analysis/Integrated_variant_effect_dataset_pipeline.ipynb`
(`d4d7770`, 2026-02-11), with a `classify_acmg` function meant to implement
Richards et al. 2015, Table 5. On 2026-08-05 (`2a98387`) the function was
ported unchanged into `src/recalculate_clingen_classification.py`, so the
script reproduced the published classifications. The notebook was removed
from the tree on 2026-08-12 (`e288556`). These are versions v1 and v2 of our
pipeline.

### The bug

The evidence-code table mapped `BA1` to `"Benign_Standalone"` (capital `S`),
but `classify_acmg` counted `"Benign_standalone"` (lowercase `s`). Python
string comparison is case-sensitive, so the count was always 0 and the rule
"any BA1 → Benign" never fired:

- A variant ClinGen called Benign on BA1 alone was recomputed as VUS.
- A variant with BA1 plus one strong and one supporting benign criterion was
  recomputed as Likely Benign.

The mismatch was already in the notebook, so the published results contain
it. It was noticed during the port and kept on purpose so that the script
would match the published output, and a test enforced it. It has since been
raised in peer review.

### The fix

`3b7196e` makes `classify_acmg` count `"Benign_Standalone"`, and a new test
requires `classify_acmg(["BA1"]) == "Benign"`. On
`data/output/maves/integrated_variant_effect_dataset.tsv.gz`, 114 rows (32
variants) carry BA1. For 110 rows (30 variants) the recomputed class changes:
103 rows go from VUS to Benign and 7 from Likely Benign to Benign. ClinGen's
own assertion is Benign for all of them. On the analysis checkpoint the fix
adds 27 benign controls and no pathogenic ones.

## 2. Aligning the classifier with Richards et al. 2015

The notebook's `classify_acmg` departed from Richards' Table 5 in other
ways too. `e41650a` fixed them, so the `richards` method now implements
Table 5 directly:

- **Combining rules.** The notebook had no "≥2 supporting benign → Likely
  Benign" rule, called 1 strong + 2 moderate pathogenic criteria Pathogenic
  instead of Likely Pathogenic, and lacked four combinations (PVS1 + PM +
  PP, PVS1 + ≥2 PP, PS + ≥2 PP and PM + ≥4 PP). Very strong benign evidence
  counted toward nothing; it is now stand-alone. Moderate benign evidence,
  which Richards doesn't define, counts like supporting evidence.
- **Conflicting evidence.** The notebook checked the pathogenic rules first,
  so evidence that met both a pathogenic and a benign rule was called
  pathogenic. Now that is VUS.
- **Evidence-code parsing.** Codes missing from the notebook's lookup table
  were silently dropped (`PS4_Very Strong`, `BP5_Stand`). Codes are now
  parsed into a criterion and a strength suffix, and an unrecognized code
  stops the script.
- **Several erepo records for one allele.** Codes from different records
  were pooled into one list. Each record is now classified on its own, and
  if the records disagree the candidate is VUS. Only one candidate has more
  than one record: CA21112664 (KCNQ4 c.825G>C), whose 2018 and 2023
  Hearing Loss VCEP records differ only in PM2 against PM2_Supporting.

These changes alter 306 rows (108 variants) of the integrated dataset. Of
the 108 variants, 69 then match ClinGen's own assertion, against 25 before.
On the analysis checkpoint they add 48 controls (43 PLP, 5 BLB) and move 38
controls between Pathogenic and Likely Pathogenic.

## 3. Decision: use the point system

We decided to combine the remaining evidence with the point system of
Tavtigian et al. 2020 (*Hum Mutat* 41:1734), which ClinGen's Sequence
Variant Interpretation working group recommends, instead of Richards'
rules. Supporting, moderate, strong and very strong criteria score 1, 2, 4
and 8 points, positive for pathogenic evidence and negative for benign. The
total sets the classification: Pathogenic ≥ 10, Likely Pathogenic 6 to 9,
VUS 0 to 5, Likely Benign −1 to −6, Benign ≤ −7. BA1 stays stand-alone
Benign. The method is `--method points`; see
`docs/recalculate_clingen_classification.md`.

With all evidence kept, the point system reproduces ClinGen's own
assertion for 94.0% of candidates with an erepo record (4,653 of 4,950 on
the v2 step-17 file), against 90.1% under Richards.

The two methods differ in three ways that matter here:

- **Offsetting.** Under points, pathogenic and benign evidence cancel out.
  For example, `PM2_Supporting,BS2` totals −3, so Likely Benign. Under
  Richards neither side reaches a classification on its own, so it is VUS.
- **A single weak criterion.** Under points, any net benign total is Likely
  Benign, so one supporting benign criterion (−1) is enough. Likely
  Pathogenic needs +6. Richards needs at least two benign criteria. We
  accept this asymmetry as part of the published method and do not adjust
  for it.
- **PVS1.** Under points, `PVS1` with `PM2_Supporting` (9 points) is Likely
  Pathogenic. Richards leaves it VUS.

On the analysis checkpoint, the point system adds 67 controls relative to
Richards, nearly all benign (60 BLB, 7 PLP), so the benign share of the set
rises from 12% to 21%. Of the 61 new benign controls, 30 are TP53, and
33 rest on a single remaining benign criterion, most often BP7 or BS2 left
after BP4 or BS3 is removed. Five controls drop out because BS2 offsets
their pathogenic evidence.

## 4. Decision: only ClinGen-determinate variants can be controls

Some variants that ClinGen classified as VUS become determinate after
recalculation: 8 under Richards and 14 under points. For a few, removing
the functional and predictor evidence is what makes them determinate. For
example, PTEN p.Ile4Val has `PM2_Supporting, PS2, PP2, BP4,
BS3_Supporting`. With all codes it is VUS under both methods, as ClinGen
found, but without BP4 and BS3_Supporting it is Likely Pathogenic. For the
rest, the expert panel's VUS call differs from the combining method applied
to the panel's own codes. Under points, for example, three PALB2 variants
whose only met code is BP1 are Likely Benign, while the PALB2 VCEP called
them VUS.

Using a variant as a control when the expert panel judged its evidence
insufficient would put our classification in place of theirs. We therefore
decided that only variants with a determinate erepo assertion (Pathogenic,
Likely Pathogenic, Likely Benign or Benign) can be controls. With
`--require-determinate-assertion`, a candidate whose erepo assertion is
Uncertain Significance stays VUS whatever its remaining evidence gives. The
option does not work the other way: a variant ClinGen classified as
determinate can still become VUS once its functional and predictor evidence
is removed, as before.

Under points, the option removes exactly the 14 controls ClinGen called VUS
(11 Likely Benign, 3 Likely Pathogenic: PALB2 4, LDLR 3, TP53 3, PTEN 2,
VHL 1, GCK 1) and changes no other control.

## Downstream effects of the adopted method

Compared with the published analysis (row 1), the adopted method (row 6)
changes only results built from the ClinGen controls. The ClinVar controls,
the classification of ClinVar VUS, gnomAD and unobserved variants, the
chi-squared tests and the ablation analysis (Extended Data Fig. 7) do not
depend on the ClinGen column.

The control set grows from 405 to 533 variants, and its benign share from
6% (25) to 20% (106). Every discordant control in the gene-specific rows is
a ClinGen PLP control that our evidence calls BLB, as before. The discordant
variants themselves barely change:

| Evidence | Published (row 1) | Adopted (row 6) | No longer discordant | Newly discordant |
|---|---|---|---|---|
| + REVEL gene-specific | 8 | 10 | none | TP53 p.Val143Ala, PTEN p.Arg15Lys |
| + AlphaMissense gene-specific | 44 | 43 | TP53 p.Arg181Cys, LDLR p.His656Asn | GCK p.Gly178Ala |
| + MutPred2 gene-specific | 3 | 4 | none | PTEN p.Arg15Lys |
| + REVEL universal | 4 | 3 | VHL p.Leu188Val | none |
| + AlphaMissense universal | 17 | 16 | TP53 p.Arg267Gln, TP53 p.Arg181Cys | GCK p.Ala378Gly |
| + MutPred2 universal | 8 | 8 | none | none |

The newly discordant variants are ClinGen P/LP controls that the original
classifier left VUS and that are Likely Pathogenic under points. Of those no
longer discordant, LDLR p.His656Asn, VHL p.Leu188Val and TP53 p.Arg267Gln
were ClinGen VUS and are no longer controls. TP53 p.Arg181Cys is VUS under
points because BS2 offsets its pathogenic evidence.

### Figures and manuscript text

The panels built from the ClinGen controls change:

- Figure 5e (ClinGen controls) and 5f (sensitivity and specificity; see the
  table above).
- Extended Data Fig. 3 g–l (ExCALIBR/OddsPath + predictor, ClinGen
  controls; g–i all variants, j–l missense).
- Extended Data Fig. 5 g–l (OddsPath + universal predictor, ClinGen
  controls).

Manuscript text that quotes these numbers needs updating from row 1 to
row 6 of the tables above:

- The control-set size and composition: 405 (380 PLP, 25 BLB) becomes 533
  (427 PLP, 106 BLB), and the per-predictor counts 388, 395 and 121 become
  510, 521 and 219.
- The discordance rates in the Results and Discussion, for example REVEL
  2.1% (8/388) → 2.0% (10/510), AlphaMissense 11.1% (44/395) → 8.3%
  (43/521) and MutPred2 2.5% (3/121) → 1.8% (4/219), and the OddsPath +
  REVEL universal concordance.
- Any explanation of the AlphaMissense discordance (mostly LDLR) should be
  checked against the regenerated outputs.
- The Methods should say that functional and predictor evidence is removed
  from each erepo record, that the remaining evidence is combined with the
  point system of Tavtigian et al. 2020 (with BA1 stand-alone benign), that
  each erepo record is classified separately and records that disagree give
  VUS, and that only variants with a determinate ClinGen classification can
  be controls.
- The response to reviewers can say that the BA1 error came from the
  original analysis and has been corrected, and summarize the table above.

## What has to be rerun

Step 18 computes `Updated_Classification_ClinGen_repo`, and everything after
it carries the column, so the rerun starts there. All commands run from the
repo root.

### 1. Variant-annotation pipeline (Stage 1), steps 18-21

Step 18 now runs `recalculate_clingen_classification` with `--method points
--require-determinate-assertion`. Steps 19 (flag variants), 20
(assayed-variant-level codes and RNA scores) and 21 (flatten and assemble)
carry the column into the final dataset. Each `--step N` reads the staged
output of step N-1, so step 17's output must already be staged from an
earlier run. `--step 21` also gzips the expanded and condensed
`integrated_variant_effect_dataset*.tsv.gz` into `data/output/maves/`. See
`docs/variant_annotation_pipeline.md` for details.

```bash
for step in 18 19 20 21; do
  scripts/run_variant_annotation_pipeline.sh --step "$step"
done
```

### 2. Analysis notebooks (Stage 2)

`Variant_Classification_analysis.ipynb` writes the `ClinGen_Repo*` control
sheets of `Supplementary_Data_5.xlsx` and the checkpoint
`data/output/reclassification/integrated_variant_effect_dataset_analysis.csv.gz`.
`OddsPath_classifications.ipynb` writes the `ClinGen_Repo*` sheets of
`Supplementary_Data_6.xlsx`.

```bash
for nb in Variant_Classification_analysis OddsPath_classifications; do
  src/scripts/run_notebook.sh --to notebook --execute \
    --ExecutePreprocessor.kernel_name=python3 \
    --ExecutePreprocessor.timeout=1800 \
    --output executed_${nb}.ipynb \
    notebooks/analysis/${nb}.ipynb
done
```

If the ExCALIBR variants of `Variant_Classification_analysis.ipynb` are in
use, rerun them the same way, then rebuild their reclassification datasets
as shown in `docs/build_variant_reclassification_dataset.md`.

### 3. Reclassification datasets

```bash
# Deduplicated reclassification dataset, one per predictor
for predictor in REVEL AM MP2; do
  src/scripts/run_build_variant_reclassification_dataset.sh --dedup --predictor "$predictor" \
    --output "data/output/reclassification/integrated_variant_effect_reclassification_${predictor}.tsv.gz"
done

# Biobank analysis input file (one row per measurement)
src/scripts/run_build_variant_reclassification_dataset.sh
```

The biobank analysis input file changes if any of its rows are affected.
That would mean redoing the external biobank analysis that uses it.

### 4. Summary statistics

Control concordance tables and the other statistics, from Supplementary
Data 5 and 6:

```bash
src/scripts/run_mave_dataset_stats.sh --output data/output/mave_dataset_stats.txt
```

### 5. Figures

```bash
# Figures 5 and 6
docker compose run --rm -w /usr/src/app/notebooks/figures/figure_5_6 \
  r-figures -e 'rmarkdown::render("Figure5_6.Rmd", output_file = "executed_Figure5_6.html")'
docker compose run --rm -w /usr/src/app/notebooks/figures/figure_5_6 \
  r-figures -e 'rmarkdown::render("Figure5_6.Rmd", output_file = "executed_Figure5_6_missense.html", params = list(consequence_filter = "missense"))'

# Extended Data Figures 3, 5, 6alt, 8, 9
docker compose run --rm -w /usr/src/app/notebooks/figures/extended_data_figure_3_5_6_8_9 \
  r-figures -e 'rmarkdown::render("Extended_data_figures.Rmd")'

# Extended Data Figure 7 (ablation); the missense-only version is the one
# used in the manuscript
src/scripts/run_ablation_variant_reclassification.sh \
  --consequence missense_only \
  --calibrated-figure data/output/figures/assets/extended_data_figure_7/ablation_missense.pdf
src/scripts/run_ablation_variant_reclassification.sh \
  --calibrated-figure data/output/figures/assets/extended_data_figure_7/ablation.pdf
```

`Extended_data_figures_gene_specific.Rmd` also has ClinGen panels, but it
reads `Supplementary_Data_6_gene_specific.xlsx`, which only the
reviewer-only gene-specific variant of `OddsPath_classifications.ipynb`
writes (see `notebooks/analysis/README_OddsPath_classifications.md`). Rerun
it only if that variant is in use.

Figures assembled from these assets then need reassembling; see
`docs/figure_assembly.md`.
