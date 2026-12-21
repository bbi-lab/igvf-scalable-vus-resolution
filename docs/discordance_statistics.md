# Discordance Statistics

`src/discordance_statistics.py` reports how often our method's classifications
of control variants contradict the controls' own classifications, under
several denominators. It was written for the reviewer response on control
discordance, and is not part of the pipeline: run it by hand when you need
the numbers.

The script writes `data/output/discordance_statistics.md`, next to
`data/output/mave_dataset_stats.md` (see `docs/mave_dataset_stats.md`). Like
everything else under `data/output/`, the report is gitignored.

## Input

Supplementary Data 5 (`data/output/supplementary_data/Supplementary_Data_5.xlsx`
by default):

| Control source | Sheets | Control label column |
|---|---|---|
| ClinVar | `controls_{REVEL,AM,MP2}_GeneSpecific` | `clnsig_group_18_25` |
| ClinGen Evidence Repository | `ClinGen_Repo_{REVEL,AM,MP2}_GeneSpecific` | `Updated_Classification_ClinGen_repo` |

Our method's classification is each sheet's `Class_REVEL`, `Class_AM` or
`Class_MP2` column: ExCALIBR/OddsPath functional evidence plus the
predictor's gene-specific calibration, falling back to genome-wide.

Pathogenic/likely pathogenic (PLP) and benign/likely benign (BLB) label sets
are imported from `src/mave_dataset_stats.py`. Rows with any other control
label are left out. The report's Table 1 therefore reproduces the
"ExCALIBR/OddsPath + <predictor> gene-specific" rows of that script's
control concordance tables.

## Report

For each control source, each predictor, and each scope (all variants,
missense, non-missense, split on `simplified_consequence`):

- **Table 1: discordance under different denominators.** Controls (with
  their PLP share), controls reverted to VUS, discordant controls over all
  controls and over determinate calls, and each direction of discordance
  (PLP → BLB, BLB → PLP) over determinate calls.
- **Table 2a: rates within each control class.** The share of PLP controls
  classified BLB or VUS, and of BLB controls classified PLP or VUS, with
  Wilson 95% intervals. Also the PLP → BLB and BLB → PLP rates among
  determinate calls in each class. Unlike Table 1's rates, these don't
  depend on the control set's PLP/BLB mix.
- **Table 2b: likelihood ratios and implied posteriors.**
  - LR (PLP call) = P(PLP call | PLP control) / P(PLP call | BLB control).
  - LR (BLB call) = P(BLB call | PLP control) / P(BLB call | BLB control).
  - The posterior probability of pathogenicity at each `--prior` (0.1 and 0.5
    by default), to compare against the ACMG thresholds (Likely Pathogenic
    ≥ 0.90, Likely Benign ≤ 0.10).
  - When a count in the ratio is zero, 0.5 is added to each count and the
    value is marked †. These are rough bounds, not estimates.
  - When a scope has no PLP or no BLB controls, the ratio is undefined and
    shown as –.
- **Table 3: Figure 5 metrics.** Sensitivity and specificity (with Wilson
  95% intervals), concordance, MCC and the share of determinate calls,
  defined as in `notebooks/figures/figure_5_6/Figure5_6.Rmd`'s confusion
  matrices, so only determinate calls count. Two extra columns give
  sensitivity and specificity with a VUS call counted as a miss.
- **Raw confusion counts.** Control label (P, B) × call (P, V, B) for every
  row. Every other number in the report is derived from these.

Percentages show one decimal place, or two below 1%, so that small rates
keep a significant digit.

`notebooks/figures/figure_5_6/Figure_5_discordance_table.R` draws a subset of
Table 1 (ClinVar and ClinGen, all variants and missense) as the Figure 5
table. See `docs/figures.md`.

## Usage

```bash
poetry run python -m src.discordance_statistics
```

Options:

| Option | Default | Purpose |
|---|---|---|
| `--controls-file` | `data/output/supplementary_data/Supplementary_Data_5.xlsx` | Workbook to read |
| `--output` | `data/output/discordance_statistics.md` | Report to write |
| `--prior` | `0.1`, `0.5` | Prior for the implied posteriors; repeat for more than one |

For example, to add a third prior:

```bash
poetry run python -m src.discordance_statistics --prior 0.1 --prior 0.5 --prior 0.02
```

Reading the workbook takes about 20 seconds.

## Tests

```bash
poetry run pytest tests/test_discordance_statistics.py
```

The tests build a small synthetic workbook, so they don't need
Supplementary Data 5.
