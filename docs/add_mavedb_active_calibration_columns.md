# Add MaveDB Active-Calibration Columns

`src/add_mavedb_active_calibration_columns.py` picks one MaveDB functional
classification per row and copies it into a single
`mavedb.active_calibration.*` column group:

| Column | Description |
|---|---|
| `mavedb.active_calibration.urn` | URN of the calibration that was selected |
| `mavedb.active_calibration.name` | Title of the selected calibration |
| `mavedb.active_calibration.url` | URL to the score set page on MaveDB |
| `mavedb.active_calibration.functional_class_label` | Functional classification label for this variant under the selected calibration |
| `mavedb.active_calibration.functional_classification` | The `functionalClassification` value (`normal`, `abnormal`, or `not_specified`) under the selected calibration |

## Source logic

`annotate_mavedb.py` (step 11 of the variant-annotation pipeline; see
`docs/variant_annotation_pipeline.md`) writes up to three sets of calibration
columns per row -- `mavedb.primary_calibration.*`,
`mavedb.investigator_provided_calibration.*`, and the optional
`mavedb.requested_calibration.*` (only present when that step was run with
`--requested-calibrations-file`). This script selects one per row, in
priority order:

1. `mavedb.requested_calibration.urn` is non-empty -> use the requested
   calibration.
2. otherwise, `mavedb.primary_calibration.name` is one of
   `--preferred-primary-calibration-name` (default: `Fayer calibration`,
   `Scott calibration`) -> use the primary calibration.
3. anything else (including a blank primary-calibration name) -> use the
   investigator-provided calibration.

The `mavedb.requested_calibration.*` columns are optional: if entirely absent
from the input, every row falls through to steps 2/3 as if no calibration had
been requested for it. Raises `click.ClickException` if the required
`mavedb.primary_calibration.*`/`mavedb.investigator_provided_calibration.*`
columns are missing, or if only some of the `mavedb.requested_calibration.*`
columns are present.

### Pinned calibrations and "none"

The pipeline's step 13 also passes `--requested-calibrations-file`, the same
`score_sets.tsv` step 11 reads. Each row's score set is taken from
`variant_urn` (the part before `#`), and two more rules apply:

- `requested_calibration_urn` is `none`: the row gets no active calibration
  (all five `mavedb.active_calibration.*` columns blank), even if MaveDB has
  calibrations for the score set. BRCA2_IGVF uses this: it had no
  calibration when the published analysis ran, and MaveDB has since gained
  an ExCALIBR calibration for it. Step 11 logs a "Requested calibration none
  not found" warning for these rows, which can be ignored.
- `requested_calibration_urn` is a calibration URN: every row of that score
  set must carry that URN in `mavedb.requested_calibration.urn`. Step 11
  leaves the requested columns blank when the URN isn't among the score
  set's calibrations (a deleted or mistyped calibration). Without this
  check those rows would silently fall back to the primary or
  investigator-provided calibration; with it, the script stops with an error
  naming the score set.

Pinning matters because MaveDB's primary and investigator-provided flags can
change after an analysis is run. For the six IGVF score sets pinned in
`score_sets.tsv` (BARD1, CTCF, G6PD, PALB2, RAD51D, XRCC2), the
investigator-provided flag moved to newly submitted ExCALIBR calibrations,
which would have replaced the "Investigator-provided functional classes"
calibrations the published analysis used.

Ported from `add_mavedb_active_calibration_columns.sh` in the sibling
`variant-annotation` project (an awk script with the column names and
priority logic above hard-coded); this version is a Dockerized Python/click
script with those column prefixes and the preferred-primary-calibration
names all exposed as CLI options, and required (rather than defaulted)
input/output file arguments.

## Usage

Locally (with the Poetry environment):

```bash
poetry run python -m src.add_mavedb_active_calibration_columns \
  data/cvfg_variants.13.tsv data/cvfg_variants.14.tsv
```

Via Docker (same image as `flag_variants`/`recalculate_clingen_classification`,
see `compose.yaml`):

```bash
src/scripts/run_add_mavedb_active_calibration_columns.sh \
  data/cvfg_variants.13.tsv data/cvfg_variants.14.tsv
```

Like `run_recalculate_clingen_classification.sh`, this wrapper maps its
input/output paths against the `/work` staging mount
(`${VARIANT_DATA_DIR:-./data}`), since it reads from the same staged pipeline
data those files live in rather than a committed repo file.

## CLI options

| Option | Default | Description |
|---|---|---|
| `--primary-prefix` | `mavedb.primary_calibration` | Column prefix for the primary-calibration columns |
| `--investigator-prefix` | `mavedb.investigator_provided_calibration` | Column prefix for the investigator-provided-calibration columns |
| `--requested-prefix` | `mavedb.requested_calibration` | Column prefix for the optional requested-calibration columns |
| `--output-prefix` | `mavedb.active_calibration` | Column prefix for the five columns this script writes |
| `--preferred-primary-calibration-name` | `Fayer calibration`, `Scott calibration` | Primary-calibration name preferred over the investigator-provided calibration when no calibration was requested for a row; repeatable for more than one name |
| `--requested-calibrations-file` | none | Score-sets TSV with `score_set_urn` and `requested_calibration_urn` columns: enforces each requested URN, and gives score sets marked `none` no active calibration (see above) |

## Stdout report

After selecting, the script prints how many rows used each calibration
source (`requested`, `primary`, `investigator_provided`, `none`), letting you sanity-check,
e.g., that the requested-calibrations file is actually being picked up for
the score sets it covers.
