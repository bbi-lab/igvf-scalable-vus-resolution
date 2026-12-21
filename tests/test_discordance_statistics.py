import math

import pandas as pd
import pytest
from click.testing import CliRunner

from src.discordance_statistics import (
    ADJUSTED_MARK,
    ALL_SCOPE,
    MISSENSE_SCOPE,
    NON_MISSENSE_SCOPE,
    PREDICTORS,
    build_denominator_table,
    build_figure5_metrics_table,
    build_likelihood_ratio_table,
    build_report,
    compute_confusion_counts,
    count_confusion,
    fmt_pct,
    likelihood_ratio,
    main,
    mcc,
    posterior,
    scope_rows,
)
from src.mave_dataset_stats import (
    BENIGN_VALUES,
    CLINGEN_CLASSIFICATION_COL,
    CONTROLS_CLINVAR_GROUP_COL,
    PATHOGENIC_VALUES,
    SIMPLIFIED_CONSEQUENCE_COL,
)

MISSENSE = "missense_variant"
SPLICE = "splicing_variant"


def _sheet(label_col, rows):
    """A controls sheet from (label, call, consequence) tuples, with every predictor's class column."""
    df = pd.DataFrame(rows, columns=[label_col, "call", SIMPLIFIED_CONSEQUENCE_COL])
    for _, class_col in PREDICTORS.values():
        df[class_col] = df["call"]
    return df.drop(columns="call")


CLINVAR_ROWS = [
    ("Pathogenic", "Pathogenic", MISSENSE),
    ("Likely pathogenic", "Likely Pathogenic", MISSENSE),
    ("Pathogenic/Likely pathogenic", "Uncertain", MISSENSE),
    ("Pathogenic", "Likely Benign", MISSENSE),  # PLP -> BLB
    ("Likely benign", "Benign", MISSENSE),
    ("Benign", "Likely Pathogenic", SPLICE),  # BLB -> PLP
    ("Benign/Likely benign", "Uncertain", SPLICE),
    ("Likely benign", "Likely Benign", SPLICE),
    ("Uncertain significance", "Pathogenic", SPLICE),  # out of scope
]
CLINGEN_ROWS = [
    ("Pathogenic", "Pathogenic", MISSENSE),
    ("Likely Pathogenic", "Benign", MISSENSE),  # PLP -> BLB
    ("Likely Benign", "Benign", SPLICE),
    ("Benign", "Uncertain", SPLICE),
]


@pytest.fixture
def controls_file(tmp_path):
    path = tmp_path / "Supplementary_Data_5.xlsx"
    with pd.ExcelWriter(path) as writer:
        for suffix, _ in PREDICTORS.values():
            _sheet(CONTROLS_CLINVAR_GROUP_COL, CLINVAR_ROWS).to_excel(
                writer, sheet_name=f"controls_{suffix}_GeneSpecific", index=False
            )
            _sheet(CLINGEN_CLASSIFICATION_COL, CLINGEN_ROWS).to_excel(
                writer, sheet_name=f"ClinGen_Repo_{suffix}_GeneSpecific", index=False
            )
    return path


def test_count_confusion_counts_each_cell_and_skips_out_of_scope_labels():
    labels = [r[0] for r in CLINVAR_ROWS]
    calls = [r[1] for r in CLINVAR_ROWS]
    counts = count_confusion(labels, calls, PATHOGENIC_VALUES, BENIGN_VALUES)
    assert counts == {"PP": 2, "PV": 1, "PB": 1, "BP": 1, "BV": 1, "BB": 2}


def test_count_confusion_rejects_mismatched_lengths():
    with pytest.raises(ValueError, match="differ in length"):
        count_confusion(["Pathogenic"], [], PATHOGENIC_VALUES, BENIGN_VALUES)


def test_scope_rows_splits_on_missense():
    df = pd.DataFrame({SIMPLIFIED_CONSEQUENCE_COL: [MISSENSE, SPLICE, MISSENSE]})
    assert len(scope_rows(df, ALL_SCOPE)) == 3
    assert len(scope_rows(df, MISSENSE_SCOPE)) == 2
    assert len(scope_rows(df, NON_MISSENSE_SCOPE)) == 1
    with pytest.raises(ValueError, match="Unknown scope"):
        scope_rows(df, "Nonsense")


def test_likelihood_ratio_plain_and_adjusted():
    lr, adjusted = likelihood_ratio(50, 100, 5, 100)
    assert lr == pytest.approx(10.0)
    assert not adjusted
    lr, adjusted = likelihood_ratio(50, 100, 0, 100)
    assert adjusted
    assert lr == pytest.approx((50.5 / 101) / (0.5 / 101))
    assert math.isnan(likelihood_ratio(1, 0, 1, 10)[0])


def test_posterior_applies_prior_odds():
    assert posterior(1.0, 0.1) == pytest.approx(0.1)
    assert posterior(9.0, 0.5) == pytest.approx(0.9)
    with pytest.raises(ValueError, match="prior"):
        posterior(2.0, 1.0)


def test_mcc_perfect_and_empty_margin():
    assert mcc(10, 0, 0, 10) == pytest.approx(1.0)
    assert mcc(10, 0, 0, 0) == 0.0


def test_fmt_pct_keeps_a_significant_digit_below_one_percent():
    assert fmt_pct(96, 12814) == "0.75%"
    assert fmt_pct(56, 2592) == "2.2%"
    assert fmt_pct(0, 10) == "0.0%"
    assert fmt_pct(1, 0) == "–"


def test_compute_confusion_counts_reads_every_source_predictor_and_scope(controls_file):
    counts = compute_confusion_counts(controls_file)
    assert len(counts) == 2 * len(PREDICTORS) * 3
    # Ordered by source, then scope, then predictor.
    assert list(counts["source"].iloc[:9].unique()) == ["ClinVar"]
    assert list(counts["scope"].iloc[:3]) == [ALL_SCOPE] * 3
    assert list(counts["predictor"].iloc[:3]) == list(PREDICTORS)
    clinvar_missense = counts[(counts["source"] == "ClinVar") & (counts["scope"] == MISSENSE_SCOPE)].iloc[0]
    assert clinvar_missense[["PP", "PV", "PB", "BP", "BV", "BB"]].tolist() == [2, 1, 1, 0, 0, 1]
    clingen_all = counts[(counts["source"] == "ClinGen") & (counts["scope"] == ALL_SCOPE)].iloc[0]
    assert clingen_all[["PP", "PV", "PB", "BP", "BV", "BB"]].tolist() == [1, 0, 1, 0, 1, 1]


def test_compute_confusion_counts_reports_a_missing_sheet(tmp_path):
    path = tmp_path / "empty.xlsx"
    pd.DataFrame({"x": [1]}).to_excel(path, sheet_name="other", index=False)
    with pytest.raises(ValueError, match="no sheet"):
        compute_confusion_counts(path)


def test_denominator_table_uses_both_denominators(controls_file):
    counts = compute_confusion_counts(controls_file)
    table = build_denominator_table(counts, "ClinVar")
    row = table[(table["Scope"] == ALL_SCOPE) & (table["Predictor"] == "REVEL")].iloc[0]
    # 8 in-scope controls, 2 VUS, 2 discordant over 6 determinate.
    assert row["Controls (PLP share)"] == "8 (50% PLP)"
    assert row["Reverted to VUS"] == "2 (25.0%)"
    assert row["Discordant / all controls"] == "2 (25.0%)"
    assert row["Discordant / determinate"] == "2/6 (33.3%)"


def test_likelihood_ratio_table_marks_adjusted_values(controls_file):
    counts = compute_confusion_counts(controls_file)
    table = build_likelihood_ratio_table(counts, "ClinGen", priors=(0.1,))
    all_rows = table[table["Scope"] == ALL_SCOPE]
    assert all_rows["LR (PLP call)"].str.endswith(ADJUSTED_MARK).all()
    assert "P(path \\| PLP call), prior 0.1" in table.columns
    # ClinGen missense has no BLB controls, so its ratios are undefined.
    missense_rows = table[table["Scope"] == MISSENSE_SCOPE]
    assert (missense_rows["LR (PLP call)"] == "\u2013").all()


def test_figure5_metrics_table_counts_determinate_calls_only(controls_file):
    counts = compute_confusion_counts(controls_file)
    table = build_figure5_metrics_table(counts, "ClinVar")
    row = table[(table["Scope"] == ALL_SCOPE) & (table["Predictor"] == "REVEL")].iloc[0]
    assert row["Sensitivity (95% CI)"].startswith("0.667")  # 2 TP / (2 TP + 1 FN)
    assert row["Sensitivity, VUS as miss"] == "0.500 (2/4)"
    assert row["Determinate calls"] == "0.750"


def test_build_report_requires_a_prior(controls_file):
    counts = compute_confusion_counts(controls_file)
    with pytest.raises(ValueError, match="prior"):
        build_report(counts, controls_file, priors=())


def test_main_writes_the_report(controls_file, tmp_path):
    output = tmp_path / "out" / "discordance_statistics.md"
    result = CliRunner().invoke(
        main, ["--controls-file", str(controls_file), "--output", str(output), "--prior", "0.2"]
    )
    assert result.exit_code == 0, result.output
    report = output.read_text()
    assert report.startswith("# Control discordance under different denominators")
    assert "## ClinGen controls" in report
    assert "prior 0.2" in report
    assert "## Raw confusion counts" in report
