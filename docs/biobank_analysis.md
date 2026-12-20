# Biobank Carrier Odds-Ratio Analysis

Figure 2i, Figure 6b, and Extended Data Figure 2 each plot carrier odds
ratios computed against a biobank cohort -- functionally classified or
predictor-scored variant carriers vs. non-carriers, per gene/dataset. That
analysis can't run inside this repo: it depends on individual-level biobank
genotype/phenotype data under access restrictions this codebase doesn't
(and shouldn't) have a path to. The workflow instead spans three
environments:

1. **This repo** builds the input: the variant list + classification
   columns the biobank analysis needs.
2. **An external biobank environment** -- currently the [All of Us
   Research Program](https://www.researchallofus.org/)'s **Researcher
   Workbench**, a access-restricted data-exploration environment -- runs
   the actual carrier/non-carrier odds-ratio computation. Nothing in this
   repo can run or automate this step.
3. **This repo** (via `src/lib/figures/load_biobank_or_table.R`) consumes
   the result and feeds it to the three figure scripts above.

## 1. Building the input (this repo)

`src/build_variant_reclassification_dataset.py`, run with no `--dedup` flag
(README.md's main pipeline, step 6 -- see
[`docs/build_variant_reclassification_dataset.md`](build_variant_reclassification_dataset.md)),
produces
`data/output/reclassification/integrated_variant_effect_biobank_input_data.tsv.gz`
-- one row per surviving variant-effect measurement, with ACMG/AMP
points/classification columns. This is the file handed off to whoever runs
the biobank-side analysis.

## 2. The external analysis (All of Us Researcher Workbench)

There is currently no scripted upload step in this repo (contrast with
`src/submit_supplementary_data_1_to_igvf.py`, which does script a portal
upload elsewhere) -- the hand-off to the Researcher Workbench is manual:
someone with Researcher Workbench access uploads the file from step 1,
joins it against the All of Us cohort, and computes carrier log-odds-ratios
(with 95% CI) per Dataset/Predictor × Grouping/Calibration × Group/Range
bin, with carrier/control counts privacy-censored at ≤ 20. The result is
exported as a TSV and released on the IGVF Data Portal (see section 3), in
the Workbench's own column schema (`Dataset/Predictor`, `Grouping/Calibration`,
`Group/Range`, `Consequence`, `LogOR`, `LogOR_LI`, `LogOR_UI`, `Carrier
cases`, `Carrier controls`, `Total cases`, `Total controls`).

This repo cannot reproduce this step -- it's included here only so the full
chain is documented, not as something to automate or re-run casually.

## 3. Consuming the result (this repo)

The analysis's author (Yuriy Sverchkov, Mark Craven lab, UW Madison)
releases the result on the IGVF Data Portal. The current release is
**[IGVFFI5542XRSO](https://data.igvf.org/tabular-files/IGVFFI5542XRSO/)**
("Biobank validation of variant classifications v1.2.0", released
2026-11-06, MD5 `210a3c7f9d14d0f4c85e3592e5cef8dd`). It supersedes
IGVFFI3804AVJR (v1.1.0), the file the three figure scripts originally read,
which had a different column layout.

The file isn't committed to this repo. Get it from either of two places
and save it as `data/input/biobank/IGVFFI5542XRSO.tsv.gz`:

- **IGVF Data Portal** (portal dataset DOI `10.65695/IGVFDS1983QTWL`):

  ```bash
  curl -L -o data/input/biobank/IGVFFI5542XRSO.tsv.gz \
    https://api.data.igvf.org/tabular-files/IGVFFI5542XRSO/@@download/IGVFFI5542XRSO.tsv.gz
  ```

- **Zenodo data-prerequisites archive**
  (https://doi.org/10.5281/zenodo.18637473): download
  `biobank__IGVFFI5542XRSO.tsv.gz` and rename it to
  `data/input/biobank/IGVFFI5542XRSO.tsv.gz`, following the archive's
  `__`-to-`/` naming rule (see the README's Data Availability section).
  It's the same file, byte for byte.

Either way, check the download:

```bash
md5 data/input/biobank/IGVFFI5542XRSO.tsv.gz   # Linux: md5sum
# expect 210a3c7f9d14d0f4c85e3592e5cef8dd
```

To check for a newer release, open the record on the portal: its
`superseded_by` field points at a newer file if one exists.

`src/lib/figures/load_biobank_or_table.R` translates the file's schema back
into the column names and vocabulary
`Figure_2i.R`/`Figure_6b.R`/`Extended_Data_Figure_2.R` were originally
written against (`Dataset`, `Gene`, `Classifier`, `Classification`,
`LogOR`, `LogOR_LI`, `LogOR_UI`, `Cases with variants`). That way the three
scripts only need a `load_biobank_or_table(path)` call in place of a plain
`read_csv()`. See that file's own comments for the exact vocabulary
mapping and how privacy-censored carrier counts (`"≤ 20"`) are handled.

## Earlier versions of this table

Before IGVFFI5542XRSO was released, the figures read an export downloaded
directly from the Researcher Workbench, `AoU-OR-estimates_2026-10-07.tsv.gz`.
IGVFFI5542XRSO contains every row of that export with identical odds ratios,
confidence intervals and carrier counts. Its 360 extra rows are mostly
additional TP53 ExCALIBR datasets and empty bins, none of which the three
figures plot. All three figures rendered from either file are identical.
