"""Report control discordance under different denominators.

Compares our method's classifications of ClinVar and ClinGen Evidence
Repository control variants with the controls' own PLP/BLB labels, for each
predictor (REVEL, AlphaMissense, MutPred2) and each scope (all variants,
missense, non-missense), and writes a Markdown report with:

- **Table 1** -- discordance over all controls and over determinate calls
  (controls classified PLP or BLB, not VUS), split by direction.
- **Table 2** -- rates within each control class (PLP controls classified
  BLB, BLB controls classified PLP, and the share of each reverted to VUS),
  likelihood ratios for a PLP call and a BLB call, and the posterior
  probability of pathogenicity they imply at each prior given.
- **Table 3** -- the Figure 5 metrics: sensitivity and specificity over
  determinate calls (with Wilson 95% CIs), concordance, MCC and the share of
  determinate calls, plus sensitivity and specificity with a VUS call counted
  as a miss.
- **Raw counts** -- the control label x call confusion counts everything
  above is derived from.

Our method's classifications are the `Class_REVEL`/`Class_AM`/`Class_MP2`
columns of Supplementary Data 5's `controls_*_GeneSpecific` (ClinVar) and
`ClinGen_Repo_*_GeneSpecific` (ClinGen) sheets, with the same control label
columns and label sets as `src/mave_dataset_stats.py`'s
`compute_control_concordance`, so Table 1 reproduces that report's
"ExCALIBR/OddsPath + <predictor> gene-specific" control concordance rows.

Not part of the pipeline: an ad hoc report written for the reviewer response
on control discordance. See docs/discordance_statistics.md.

Usage:
    python -m src.discordance_statistics
    python -m src.discordance_statistics --controls-file <Supplementary_Data_5.xlsx> \\
        --output data/output/discordance_statistics.md --prior 0.1 --prior 0.5
"""

import datetime
import math
from pathlib import Path

import click
import pandas as pd
from statsmodels.stats.proportion import proportion_confint

from src.mave_dataset_stats import (
    BENIGN_VALUES,
    CLASS_BENIGN_VALUES,
    CLASS_PATHOGENIC_VALUES,
    CLINGEN_CLASSIFICATION_COL,
    CONTROLS_CLINVAR_GROUP_COL,
    DEFAULT_CONTROLS_FILE,
    MISSENSE_CONSEQUENCE_VALUE,
    PATHOGENIC_VALUES,
    SIMPLIFIED_CONSEQUENCE_COL,
)

DEFAULT_OUTPUT = Path("data/output/discordance_statistics.md")
DEFAULT_PRIORS = (0.10, 0.50)

# {predictor: (sheet-name suffix, our method's classification column)}
PREDICTORS = {
    "REVEL": ("REVEL", "Class_REVEL"),
    "AlphaMissense": ("AM", "Class_AM"),
    "MutPred2": ("MP2", "Class_MP2"),
}

# {control source: (sheet-name template, control label column, PLP labels, BLB labels)}
CONTROL_SOURCES = {
    "ClinVar": ("controls_{}_GeneSpecific", CONTROLS_CLINVAR_GROUP_COL, PATHOGENIC_VALUES, BENIGN_VALUES),
    "ClinGen": (
        "ClinGen_Repo_{}_GeneSpecific",
        CLINGEN_CLASSIFICATION_COL,
        CLASS_PATHOGENIC_VALUES,
        CLASS_BENIGN_VALUES,
    ),
}

ALL_SCOPE = "All"
MISSENSE_SCOPE = "Missense"
NON_MISSENSE_SCOPE = "Non-missense"
SCOPES = (ALL_SCOPE, MISSENSE_SCOPE, NON_MISSENSE_SCOPE)

# Confusion-count columns: control label (P = PLP, B = BLB) x our call (P = PLP, V = VUS, B = BLB).
COUNT_COLUMNS = ("PP", "PV", "PB", "BP", "BV", "BB")

# Marks a likelihood ratio (and posteriors from it) computed with the 0.5 zero-cell adjustment.
ADJUSTED_MARK = "†"

TITLE = "Control discordance under different denominators"
FIGURE5_METRICS_NOTE = (
    "Sensitivity, specificity, concordance and MCC count determinate calls only, as in "
    "`notebooks/figures/figure_5_6/Figure5_6.Rmd`. Determinate calls is their share of all controls. "
    "The last two columns count a VUS call as a miss."
)


def count_confusion(labels, calls, plp_labels, blb_labels):
    """Control label x call counts for one set of controls.

    `labels` holds each row's control label and `calls` our method's
    classification. Rows whose label is in neither `plp_labels` nor
    `blb_labels` are out of scope and not counted. A call is PLP if it is in
    `CLASS_PATHOGENIC_VALUES`, BLB if in `CLASS_BENIGN_VALUES`, and VUS
    otherwise. Returns a dict keyed by `COUNT_COLUMNS`.
    """
    labels = pd.Series(labels).reset_index(drop=True)
    calls = pd.Series(calls).reset_index(drop=True)
    if len(labels) != len(calls):
        raise ValueError(f"labels and calls differ in length ({len(labels)} vs {len(calls)})")
    is_plp = labels.isin(plp_labels)
    is_blb = labels.isin(blb_labels)
    call_plp = calls.isin(CLASS_PATHOGENIC_VALUES)
    call_blb = calls.isin(CLASS_BENIGN_VALUES)
    call_vus = ~call_plp & ~call_blb
    masks = {
        "PP": is_plp & call_plp,
        "PV": is_plp & call_vus,
        "PB": is_plp & call_blb,
        "BP": is_blb & call_plp,
        "BV": is_blb & call_vus,
        "BB": is_blb & call_blb,
    }
    return {key: int(mask.sum()) for key, mask in masks.items()}


def scope_rows(df, scope):
    """Restrict a controls sheet to one of `SCOPES` by `SIMPLIFIED_CONSEQUENCE_COL`."""
    if scope == ALL_SCOPE:
        return df
    is_missense = df[SIMPLIFIED_CONSEQUENCE_COL] == MISSENSE_CONSEQUENCE_VALUE
    if scope == MISSENSE_SCOPE:
        return df[is_missense]
    if scope == NON_MISSENSE_SCOPE:
        return df[~is_missense]
    raise ValueError(f"Unknown scope {scope!r}; expected one of {SCOPES}")


def compute_confusion_counts(controls_file):
    """Confusion counts for every control source x predictor x scope.

    Reads each predictor's ClinVar and ClinGen sheets from `controls_file`
    (Supplementary Data 5). Returns a DataFrame with columns `source`,
    `predictor`, `scope` and `COUNT_COLUMNS`, one row per combination,
    ordered by source, then scope, then predictor (each in the order of
    `CONTROL_SOURCES`, `SCOPES` and `PREDICTORS`).
    """
    workbook = pd.ExcelFile(controls_file)
    rows = []
    for source, (sheet_template, label_col, plp_labels, blb_labels) in CONTROL_SOURCES.items():
        for predictor, (suffix, class_col) in PREDICTORS.items():
            sheet = sheet_template.format(suffix)
            if sheet not in workbook.sheet_names:
                raise ValueError(f"{controls_file} has no sheet {sheet!r}")
            df = workbook.parse(sheet, usecols=[label_col, class_col, SIMPLIFIED_CONSEQUENCE_COL])
            for scope in SCOPES:
                scoped = scope_rows(df, scope)
                counts = count_confusion(scoped[label_col], scoped[class_col], plp_labels, blb_labels)
                rows.append({"source": source, "predictor": predictor, "scope": scope, **counts})
    sort_keys = {
        "_source": lambda t: t["source"].map(list(CONTROL_SOURCES).index),
        "_scope": lambda t: t["scope"].map(SCOPES.index),
        "_predictor": lambda t: t["predictor"].map(list(PREDICTORS).index),
    }
    return (
        pd.DataFrame(rows)
        .assign(**sort_keys)
        .sort_values(list(sort_keys))
        .drop(columns=list(sort_keys))
        .reset_index(drop=True)
    )


def derived_counts(row):
    """Totals derived from one row of confusion counts."""
    n_plp = row["PP"] + row["PV"] + row["PB"]
    n_blb = row["BP"] + row["BV"] + row["BB"]
    n = n_plp + n_blb
    vus = row["PV"] + row["BV"]
    return {
        "n_plp": n_plp,
        "n_blb": n_blb,
        "n": n,
        "vus": vus,
        "determinate": n - vus,
        "discordant": row["PB"] + row["BP"],
    }


def wilson_interval(k, n):
    """Wilson score 95% interval for k successes in n trials, or (nan, nan) if n is 0."""
    if n == 0:
        return (math.nan, math.nan)
    low, high = proportion_confint(k, n, method="wilson")
    return (float(low), float(high))


def likelihood_ratio(k_plp, n_plp, k_blb, n_blb):
    """P(call | PLP control) / P(call | BLB control).

    If either count is zero the ratio is undefined (or zero), so 0.5 is added
    to each count and 1 to each total (the Haldane adjustment). Returns
    (ratio, adjusted).
    """
    if n_plp == 0 or n_blb == 0:
        return (math.nan, False)
    adjusted = k_plp == 0 or k_blb == 0
    if adjusted:
        k_plp, k_blb, n_plp, n_blb = k_plp + 0.5, k_blb + 0.5, n_plp + 1, n_blb + 1
    return ((k_plp / n_plp) / (k_blb / n_blb), adjusted)


def posterior(lr, prior):
    """Posterior probability of pathogenicity from a likelihood ratio and a prior."""
    if not 0 < prior < 1:
        raise ValueError(f"prior must be strictly between 0 and 1, got {prior}")
    if math.isnan(lr):
        return math.nan
    odds = prior / (1 - prior) * lr
    return odds / (1 + odds)


def mcc(tp, fn, fp, tn):
    """Matthews correlation coefficient, or 0 if any margin is empty (as Figure5_6.Rmd does)."""
    denominator = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    if denominator == 0:
        return 0.0
    return (tp * tn - fp * fn) / denominator


def fmt_n(n):
    return f"{n:,}"


def fmt_pct(k, n):
    """k/n as a percentage: one decimal, or two below 1% so small rates keep a significant digit."""
    if n == 0:
        return "–"
    pct = 100 * k / n
    return f"{pct:.2f}%" if 0 < pct < 1 else f"{pct:.1f}%"


def fmt_count_pct(k, n):
    return f"{fmt_n(k)} ({fmt_pct(k, n)})"


def fmt_ratio_pct(k, n):
    return f"{fmt_n(k)}/{fmt_n(n)} ({fmt_pct(k, n)})"


def fmt_rate_ci(k, n):
    if n == 0:
        return "–"
    low, high = wilson_interval(k, n)
    return f"{fmt_n(k)}/{fmt_n(n)} = {fmt_pct(k, n)} ({100 * low:.1f}–{100 * high:.1f})"


def fmt_prop_ci(k, n):
    if n == 0:
        return "–"
    low, high = wilson_interval(k, n)
    return f"{k / n:.3f} ({low:.3f}–{high:.3f})"


def fmt_marked(value, spec, adjusted):
    """Format a likelihood ratio or posterior, marking adjusted values and showing an undefined one as a dash."""
    if math.isnan(value):
        return "\u2013"
    text = format(value, spec)
    return f"{text}{ADJUSTED_MARK}" if adjusted else text


def build_denominator_table(counts, source):
    """Table 1: discordance over all controls and over determinate calls."""
    rows = []
    for _, row in counts[counts["source"] == source].iterrows():
        d = derived_counts(row)
        rows.append(
            {
                "Scope": row["scope"],
                "Predictor": row["predictor"],
                "Controls (PLP share)": f"{fmt_n(d['n'])} ({100 * d['n_plp'] / d['n']:.0f}% PLP)" if d["n"] else "0",
                "Reverted to VUS": fmt_count_pct(d["vus"], d["n"]),
                "Discordant / all controls": fmt_count_pct(d["discordant"], d["n"]),
                "Discordant / determinate": fmt_ratio_pct(d["discordant"], d["determinate"]),
                "PLP→BLB / determinate": fmt_count_pct(row["PB"], d["determinate"]),
                "BLB→PLP / determinate": fmt_count_pct(row["BP"], d["determinate"]),
            }
        )
    return pd.DataFrame(rows)


def build_class_rate_table(counts, source):
    """Table 2a: rates within each control class."""
    rows = []
    for _, row in counts[counts["source"] == source].iterrows():
        d = derived_counts(row)
        rows.append(
            {
                "Scope": row["scope"],
                "Predictor": row["predictor"],
                "PLP controls → BLB (95% CI)": fmt_rate_ci(row["PB"], d["n_plp"]),
                "PLP controls → VUS": fmt_count_pct(row["PV"], d["n_plp"]),
                "BLB controls → PLP (95% CI)": fmt_rate_ci(row["BP"], d["n_blb"]),
                "BLB controls → VUS": fmt_count_pct(row["BV"], d["n_blb"]),
                "PLP→BLB, of determinate PLP controls": fmt_ratio_pct(row["PB"], row["PP"] + row["PB"]),
                "BLB→PLP, of determinate BLB controls": fmt_ratio_pct(row["BP"], row["BP"] + row["BB"]),
            }
        )
    return pd.DataFrame(rows)


def build_likelihood_ratio_table(counts, source, priors):
    """Table 2b: likelihood ratios for a PLP and a BLB call, and the posteriors they imply."""
    rows = []
    for _, row in counts[counts["source"] == source].iterrows():
        d = derived_counts(row)
        lr_plp, adj_plp = likelihood_ratio(row["PP"], d["n_plp"], row["BP"], d["n_blb"])
        lr_blb, adj_blb = likelihood_ratio(row["PB"], d["n_plp"], row["BB"], d["n_blb"])
        out = {
            "Scope": row["scope"],
            "Predictor": row["predictor"],
            "LR (PLP call)": fmt_marked(lr_plp, ".0f", adj_plp),
            "LR (BLB call)": fmt_marked(lr_blb, ".3f", adj_blb),
        }
        for prior in priors:
            out[f"P(path \\| PLP call), prior {prior:g}"] = fmt_marked(posterior(lr_plp, prior), ".3f", adj_plp)
            out[f"P(path \\| BLB call), prior {prior:g}"] = fmt_marked(posterior(lr_blb, prior), ".4f", adj_blb)
        rows.append(out)
    return pd.DataFrame(rows)


def build_figure5_metrics_table(counts, source):
    """Table 3: the Figure 5 metrics, plus sensitivity and specificity counting VUS as a miss."""
    rows = []
    for _, row in counts[counts["source"] == source].iterrows():
        d = derived_counts(row)
        tp, fn, fp, tn = row["PP"], row["PB"], row["BP"], row["BB"]
        rows.append(
            {
                "Scope": row["scope"],
                "Predictor": row["predictor"],
                "TP": fmt_n(tp),
                "FN": fmt_n(fn),
                "FP": fmt_n(fp),
                "TN": fmt_n(tn),
                "Sensitivity (95% CI)": fmt_prop_ci(tp, tp + fn),
                "Specificity (95% CI)": fmt_prop_ci(tn, tn + fp),
                "Concordance": f"{(tp + tn) / d['determinate']:.3f}" if d["determinate"] else "–",
                "MCC": f"{mcc(tp, fn, fp, tn):.3f}",
                "Determinate calls": f"{d['determinate'] / d['n']:.3f}" if d["n"] else "–",
                "Sensitivity, VUS as miss": f"{tp / d['n_plp']:.3f} ({fmt_n(tp)}/{fmt_n(d['n_plp'])})"
                if d["n_plp"]
                else "–",
                "Specificity, VUS as miss": f"{tn / d['n_blb']:.3f} ({fmt_n(tn)}/{fmt_n(d['n_blb'])})"
                if d["n_blb"]
                else "–",
            }
        )
    return pd.DataFrame(rows)


def build_raw_counts_table(counts):
    table = counts.rename(columns={"source": "Source", "predictor": "Predictor", "scope": "Scope"})
    return table[["Source", "Predictor", "Scope", *COUNT_COLUMNS]]


def _markdown(table):
    return table.to_markdown(index=False)


def _definitions(controls_file, priors):
    prior_text = " and ".join(f"{p:g}" for p in priors)
    return f"""## Data and definitions

- **Source:** `{controls_file}` (Supplementary Data 5).
  - ClinVar controls: sheets `controls_{{REVEL,AM,MP2}}_GeneSpecific`, control label `{CONTROLS_CLINVAR_GROUP_COL}`.
  - ClinGen Evidence Repository controls: sheets `ClinGen_Repo_{{REVEL,AM,MP2}}_GeneSpecific`, control label
    `{CLINGEN_CLASSIFICATION_COL}`.
- **Classification:** our method -- ExCALIBR/OddsPath functional evidence plus the predictor's gene-specific
  calibration, falling back to genome-wide (`Class_REVEL`, `Class_AM`, `Class_MP2`). Label sets match
  `src/mave_dataset_stats.py`'s `compute_control_concordance`, so Table 1 reproduces that report's
  "ExCALIBR/OddsPath + <predictor> gene-specific" control concordance rows.
- **Scope:** Missense is `{SIMPLIFIED_CONSEQUENCE_COL} == "{MISSENSE_CONSEQUENCE_VALUE}"`; non-missense is every
  other row.
- **Determinate:** a control classified PLP or BLB, not VUS.
- **Discordant:** a PLP control classified BLB, or a BLB control classified PLP.
- **Likelihood ratios:** LR (PLP call) = P(PLP call | PLP control) / P(PLP call | BLB control), and LR (BLB call)
  = P(BLB call | PLP control) / P(BLB call | BLB control). They describe whole call categories, not point
  totals. Where a count is zero the ratio is undefined, so 0.5 is added to each count; those values are marked
  {ADJUSTED_MARK} and are rough bounds, not estimates.
- **Posterior:** prior odds x LR, converted to a probability, at priors of {prior_text}. ACMG thresholds:
  Likely Pathogenic >= 0.90, Pathogenic >= 0.99, Likely Benign <= 0.10.
- **95% CIs:** Wilson score intervals."""


def build_report(counts, controls_file, priors=DEFAULT_PRIORS, generated=None):
    """The full Markdown report from `compute_confusion_counts` output."""
    if not priors:
        raise ValueError("at least one prior is required")
    generated = generated or datetime.datetime.now().astimezone().date().isoformat()
    sections = [
        f"# {TITLE}",
        f"Generated {generated} by `src/discordance_statistics.py`. See `docs/discordance_statistics.md`.",
        _definitions(controls_file, priors),
    ]
    for source in CONTROL_SOURCES:
        sections += [
            f"## {source} controls",
            "### Table 1. Discordance under different denominators",
            _markdown(build_denominator_table(counts, source)),
            "### Table 2a. Rates within each control class",
            _markdown(build_class_rate_table(counts, source)),
            "### Table 2b. Likelihood ratios and implied posteriors",
            _markdown(build_likelihood_ratio_table(counts, source, priors)),
            "### Table 3. Figure 5 metrics",
            FIGURE5_METRICS_NOTE,
            _markdown(build_figure5_metrics_table(counts, source)),
        ]
    sections += [
        "## Raw confusion counts",
        "Control label x call: P = PLP, V = VUS, B = BLB (e.g. PB = PLP control classified BLB).",
        _markdown(build_raw_counts_table(counts)),
    ]
    return "\n\n".join(sections) + "\n"


@click.command()
@click.option(
    "--controls-file",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=DEFAULT_CONTROLS_FILE,
    show_default=True,
    help="Supplementary Data 5 workbook with the controls_* and ClinGen_Repo_* sheets.",
)
@click.option(
    "--output",
    type=click.Path(dir_okay=False, path_type=Path),
    default=DEFAULT_OUTPUT,
    show_default=True,
    help="Markdown report to write.",
)
@click.option(
    "--prior",
    "priors",
    type=float,
    multiple=True,
    default=DEFAULT_PRIORS,
    show_default=True,
    help="Prior probability of pathogenicity for the implied posteriors; repeat for more than one.",
)
def main(controls_file, output, priors):
    """Write the control discordance report."""
    try:
        counts = compute_confusion_counts(controls_file)
        report = build_report(counts, controls_file, priors)
    except ValueError as exc:
        raise click.ClickException(str(exc)) from exc
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(report)
    click.echo(f"Wrote {output}")


if __name__ == "__main__":
    main()
