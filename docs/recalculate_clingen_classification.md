# Recalculate ClinGen Classification

`src/recalculate_clingen_classification.py` adds two columns to a CVFG
variants TSV, recomputing each row's ClinGen Evidence Repository (erepo)
classification after discarding functional-assay and computational
predictor evidence codes:

| Column | Description |
|---|---|
| `Updated_Classification_ClinGen_repo` | ACMG/AMP classification recomputed from the remaining evidence codes |
| `Updated_Evidence Codes_ClinGen_repo` | The remaining evidence codes themselves (comma-separated) -- what the classification was computed from |

These are PS3 and BS3 (functional studies) and PP3 and BP4 (computational
predictor evidence), including their
`_Supporting`/`_Moderate`/`_Strong`/`_Very_Strong` strength variants -- so the
recomputed classification reflects clinical/population evidence only.

## Combining methods

`--method` chooses how each record's remaining evidence codes are combined
into a classification:

- **`richards`**: the ACMG/AMP combining rules of Richards et al.
  2015, Table 5 (see "Corrections to the notebook logic" below).
- **`points`** (default): the point-based system of Tavtigian et al. 2020 ("Fitting a
  naturally scaled point system to the ACMG/AMP variant classification
  guidelines", *Hum Mutat* 41:1734), which ClinGen's Sequence Variant
  Interpretation working group recommends. Each criterion scores points by
  the strength it was applied at, positive for pathogenic and negative for
  benign evidence, and the record's total sets the classification:

  | Strength | Points |
  |---|---|
  | Supporting | ±1 |
  | Moderate | ±2 |
  | Strong | ±4 |
  | Very strong | ±8 |

  | Total | Classification |
  |---|---|
  | ≥ 10 | Pathogenic |
  | 6 to 9 | Likely Pathogenic |
  | 0 to 5 | VUS |
  | −1 to −6 | Likely Benign |
  | ≤ −7 | Benign |

  `BA1` scores no points: as in Tavtigian, it stays stand-alone `Benign`
  whatever the other evidence. (In the v2 step-17 file no `BA1` record has
  enough pathogenic evidence, 6 points or more, to conflict with it.)

The two methods differ in three main ways:

- Under points, pathogenic and benign evidence offset each other. Richards
  instead calls a record `VUS` when each side reaches a classification on
  its own, and otherwise lets the side that reaches one decide.
- Under points, any net benign evidence is `Likely Benign`: a single
  supporting benign criterion (−1) is enough. Richards needs two.
- Under points, `PVS1` alone (8) is `Likely Pathogenic`. Richards needs
  more evidence alongside it.

On the v2 step-17 file, of the 4,950 candidates with an erepo record,
4,229 get the same classification both ways. Most of the rest (566) move
from `VUS` to `Likely Benign`, nearly all because `BS2` (or
`BS2_Supporting`) now outweighs weak pathogenic evidence such as
`PM2_Supporting`. Another 63 move from `Likely Pathogenic` to `VUS`, where
`BS2` now offsets moderate pathogenic evidence; 31 move from `VUS` to
`Likely Pathogenic`.

## Limiting controls to ClinGen's determinate classifications

`--require-determinate-assertion`, on by default, keeps every candidate
whose erepo assertion is `Uncertain Significance` as `VUS`, whatever its remaining
evidence gives. Only candidates ClinGen itself classified as Pathogenic,
Likely Pathogenic, Likely Benign or Benign can then come out determinate,
so removing assay and predictor evidence never turns a ClinGen VUS into a
control. It needs `--classification-col`. Turn it off with
`--no-require-determinate-assertion`. The erepo pipeline collapses
identical assertions, so they can't be matched to records one by one: if
any of a candidate's assertions is `Uncertain Significance`, the whole
candidate is `VUS`.

The option only stops VUS from becoming determinate. A determinate
assertion can still recalculate to `VUS` once assay and predictor evidence
is removed, and the agreement check below, which uses unstripped evidence,
ignores the option.

On the v2 step-17 file with `--method points`, the option keeps 71
candidates as `VUS` (51 that would otherwise be `Likely Benign` and 20
`Likely Pathogenic`); all 1,279 candidates with a VUS assertion are `VUS`.
On the analysis checkpoint it removes 14 controls (11 Likely Benign, 3
Likely Pathogenic: PALB2 4, LDLR 3, TP53 3, PTEN 2, VHL 1, GCK 1), leaving
533. See `docs/clingen_control_recalculation.md`.

## Source logic

Both columns were originally ported from
`notebooks/analysis/Integrated_variant_effect_dataset_pipeline.ipynb`'s
`filter_and_recalculate` (which strips the codes and re-joins what's left)
and `classify_acmg` (which combines evidence-code strengths into an ACMG/AMP
call) functions. `classify_acmg` has since been rewritten to follow the
published combining rules (see "Corrections to the notebook logic" below).
The script works on the erepo-annotated
`clingen_evidence_repository.Applied Evidence Codes (Met)` column produced by
`annotate_erepo.py` (step 8 of the variant-annotation pipeline; see
`docs/variant_annotation_pipeline.md`).

That notebook worked from a flat erepo dump -- one row per classification,
evidence codes as a single comma-separated string. `annotate_erepo.py`
instead produces a **pipe-delimited** column, aligned one segment per
`mapped_hgvs_c` DNA candidate (the same convention `flag_variants.py`'s
`Flag` column uses). This script recalculates each candidate's segment
independently and re-joins the two results with `|` in the same order.

When a segment holds evidence from more than one matching erepo record
(e.g. two expert panels classified the same variant), `annotate_erepo.py`
joins the records with `" | "`, and its pipe-sanitizing then rewrites that
separator to `" ; "`. The script accepts either separator and classifies
each record on its own; codes from different records are never pooled. If
all of a candidate's records give the same classification, that is the
result; if they disagree, the candidate is `VUS`. The remaining evidence is
written per record, separated by `" ; "`.

A candidate with no erepo record (empty segment in the `--classification-col`
Assertion column) gets an empty classification and an empty evidence
string. A candidate with a record but no met evidence codes (ClinGen
evaluated it and applied no criteria) gets `VUS`. (The notebook's
`filter_and_recalculate` returned `VUS` for its `NaN` case, which made an
unmatched variant look like one ClinGen had evaluated. Downstream filters
keep only non-null, non-`VUS` values, so the change doesn't alter which
variants they select.)

### Corrections to the notebook logic

The notebook's `classify_acmg` did not follow the ACMG/AMP combining rules
(Richards et al. 2015, Table 5). Its worst error was that `BA1` never
counted, because of a case mismatch between its evidence-code table
(`"Benign_Standalone"`) and the string it counted (`"Benign_standalone"`).
The published classifications contain these errors. This script originally
kept them to match the published output; it now implements Table 5,
including:

- conflict handling: if the pathogenic and benign evidence each reach a
  classification on their own, the result is `VUS`;
- very strong benign evidence (e.g. `BP5_Very`) treated as stand-alone, and
  moderate benign evidence counted like supporting evidence;
- each criterion counted once, at the strength it was applied (a suffix such
  as `_Supporting` or `_Very Strong` overrides the default).

Codes are parsed into criterion and strength rather than looked up in a
fixed table. An unrecognized code, or a criterion applied twice in one
record, stops the script with an error instead of being silently ignored.
Assay and predictor evidence is stripped by criterion (PS3, BS3, PP3, BP4)
at any strength.

See [`clingen_control_recalculation.md`](clingen_control_recalculation.md)
for each error, its history, and its effect on the data.

## Usage

Locally (with the Poetry environment):

```bash
poetry run python -m src.recalculate_clingen_classification \
  data/cvfg_variants.17.tsv data/cvfg_variants.18.tsv
```

Via Docker (same image as `flag_variants`, see `compose.yaml`):

```bash
src/scripts/run_recalculate_clingen_classification.sh \
  data/cvfg_variants.17.tsv data/cvfg_variants.18.tsv
```

With no options, either command uses the point system and keeps ClinGen
VUS out of the controls, the configuration adopted for the revised data
(the pipeline's step 18 also passes both options explicitly). Add
`--method richards` for the Richards et al. 2015 rules, and
`--no-require-determinate-assertion` to let any candidate come out
determinate.

The library functions (`classify_acmg`, `recalculate_candidate`,
`compute_updated_classifications` and the rest) keep their own defaults,
`method="richards"` and `require_determinate=False`; only the command line
defaults to points with determinate assertions required.

Like `run_flag_variants.sh`, this wrapper maps its input/output paths against
the `/work` staging mount (`${VARIANT_DATA_DIR:-./data}`), since it reads
from the same staged pipeline data those files live in rather than a
committed repo file.

## CLI options

| Option | Default | Description |
|---|---|---|
| `--evidence-codes-col` | `clingen_evidence_repository.Applied Evidence Codes (Met)` | Column with pipe-delimited erepo "Applied Evidence Codes (Met)" values |
| `--classification-col` | `clingen_evidence_repository.Assertion` | Column with the unmodified erepo classification, used for the stdout report's before/after breakdown (not written to the output file) |
| `--method` | `points` | How to combine evidence codes: `richards` (Richards et al. 2015 rules) or `points` (Tavtigian et al. 2020 point system); see "Combining methods" |
| `--require-determinate-assertion` / `--no-require-determinate-assertion` | on | Keep candidates whose erepo assertion is Uncertain Significance as `VUS`; see "Limiting controls to ClinGen's determinate classifications" |

Raises `click.ClickException` if `--evidence-codes-col` or
`--classification-col` isn't present in the input file, or if an evidence
code can't be parsed.

## Stdout report

After recalculating, the script prints how many candidates were matched by
more than one erepo record, and how many of those had records whose
recalculated classifications disagreed (and so were set to `VUS`). With
`--require-determinate-assertion` (the default) it also prints how many candidates with a
VUS assertion it kept as `VUS` although their remaining evidence is
determinate. It then
prints per-candidate classification counts
two ways: by the newly recomputed `Updated_Classification_ClinGen_repo`
column, and by the unmodified `--classification-col` column (erepo's own
`Assertion` field, before this script removes assay and predictor evidence) --
letting you compare how many candidates moved between categories.

Before those counts it prints a check on the combining rules: with nothing
stripped, how many candidates with an erepo assertion recalculate to
ClinGen's own classification (for a candidate with several records, the
set of recalculated classifications must equal the set of assertions). On
the v2 step-17 file this is 4,460 of 4,950 (90.1%) with `--method
richards` and 4,653 of 4,950 (94.0%) with `--method points`. Under
Richards, the 490 disagreeing candidates are 65 unique variants; 405 of the candidates are TP53 VCEP
classifications, repeated across TP53 score sets. The most common pattern
(162 candidates) is weak pathogenic evidence (e.g. PM2, PP4) alongside
benign evidence: Table 5 gives Likely Benign, but the VCEP called it VUS.
The disagreements reflect VCEP-specific handling of contradicting evidence,
so treat the number as a regression check: a sudden drop points to new
evidence-code spellings or a change in the erepo export. In both
breakdowns a candidate with no erepo match (empty segment) is reported as
`(no erepo match)` rather than lumped in with `VUS`.
