import pandas as pd
import pytest
from click.testing import CliRunner

from src.recalculate_clingen_classification import (
    CLASSIFICATION_COL,
    EVIDENCE_COL,
    classify_acmg,
    compute_updated_classifications,
    filter_and_recalculate,
    main,
    parse_evidence_code,
    recalculate_candidate,
    recalculate_row,
    records_in_segment,
)


@pytest.mark.parametrize(
    "codes, expected",
    [
        # Pathogenic (Richards et al. 2015, Table 5)
        (["PVS1", "PS1"], "Pathogenic"),
        (["PVS1", "PM1", "PM2"], "Pathogenic"),
        (["PVS1", "PM1", "PP1"], "Pathogenic"),
        (["PVS1", "PP1", "PP2"], "Pathogenic"),
        (["PS1", "PS2"], "Pathogenic"),
        (["PS1", "PM1", "PM2", "PM3"], "Pathogenic"),
        (["PS1", "PM1", "PM2", "PP1", "PP2"], "Pathogenic"),
        (["PS1", "PM1", "PP1", "PP2", "PP4", "PP5"], "Pathogenic"),
        # Likely Pathogenic
        (["PVS1", "PM1"], "Likely Pathogenic"),
        (["PS1", "PM1"], "Likely Pathogenic"),
        (["PS1", "PM1", "PM2"], "Likely Pathogenic"),
        (["PS1", "PP1", "PP2"], "Likely Pathogenic"),
        (["PM1", "PM2", "PM3"], "Likely Pathogenic"),
        (["PM1", "PM2", "PP1", "PP2"], "Likely Pathogenic"),
        (["PM1", "PP1", "PP2", "PP4", "PP5"], "Likely Pathogenic"),
        # Not enough for either
        (["PVS1"], "VUS"),
        (["PM1", "PM2", "PP1"], "VUS"),
        (["PS1", "PP1"], "VUS"),
        # Benign / Likely Benign
        (["BA1"], "Benign"),
        (["BS1", "BS2"], "Benign"),
        (["BS1", "BP1"], "Likely Benign"),
        (["BP1", "BP2"], "Likely Benign"),
        (["BS1"], "VUS"),
        (["BP1"], "VUS"),
        # Strength suffixes override the default strength
        (["PS2_Very", "PM1"], "Likely Pathogenic"),
        (["PS4_Very Strong", "PM2_Supporting", "PP4_Moderate"], "Pathogenic"),
        (["PM2_Supporting", "PM1", "PM5"], "VUS"),
        (["BS1_Supporting", "BP2"], "Likely Benign"),
        (["BP5_Very"], "Benign"),
        (["BP5_Stand", "BS1_Supporting"], "Benign"),
        (["BS1_Moderate", "BP2"], "Likely Benign"),
        (["BS1", "BS2_Moderate"], "Likely Benign"),
        # Contradictory evidence
        (["PS1", "PS2", "BS1", "BS2"], "VUS"),
        (["PVS1", "PM1", "BA1"], "VUS"),
        (["PM2", "PP4", "BP7", "BP2"], "Likely Benign"),
        ([], "VUS"),
    ],
)
def test_classify_acmg(codes, expected):
    assert classify_acmg(codes) == expected


def test_classify_acmg_ba1_is_standalone_benign():
    """BA1 alone is Benign (see docs/clingen_reclassification_ba1_bug.md)."""
    assert classify_acmg(["BA1"]) == "Benign"
    assert classify_acmg(["BA1", "BS1", "BP1"]) == "Benign"
    assert classify_acmg(["BA1", "PM2"]) == "Benign"


def test_filter_and_recalculate_keeps_ba1():
    assert filter_and_recalculate("BA1,BP4") == ("Benign", "BA1")


@pytest.mark.parametrize("code", ["NOT_A_CODE", "BM1", "PM7", "PM2_Weak", "BA1_Strong"])
def test_classify_acmg_unrecognized_code_raises(code):
    with pytest.raises(ValueError, match="Unrecognized"):
        classify_acmg([code])


def test_classify_acmg_repeated_criterion_raises():
    with pytest.raises(ValueError, match="more than once"):
        classify_acmg(["PM2", "PM2_Supporting"])


def test_parse_evidence_code():
    assert parse_evidence_code("PM2") == ("PM2", "Pathogenic", "Moderate")
    assert parse_evidence_code("PM2_Supporting") == ("PM2", "Pathogenic", "Supporting")
    assert parse_evidence_code("PS4_Very Strong") == ("PS4", "Pathogenic", "Very_Strong")
    assert parse_evidence_code("BP5_Stand") == ("BP5", "Benign", "Very_Strong")
    assert parse_evidence_code("BA1") == ("BA1", "Benign", "Standalone")


def test_records_in_segment():
    assert records_in_segment("PM2,PP3") == [["PM2", "PP3"]]
    assert records_in_segment("PM2,PP3 ; BS1") == [["PM2", "PP3"], ["BS1"]]
    assert records_in_segment("PM2,PP3 | BS1") == [["PM2", "PP3"], ["BS1"]]
    assert records_in_segment("PM2,PP3 ; PM2,PP3") == [["PM2", "PP3"]]
    assert records_in_segment("") == []


def test_filter_and_recalculate_classifies_records_separately():
    # Pooled, PM1 and PM5 would each count twice (4 moderate -> Likely
    # Pathogenic). Separately, the records disagree, so the result is VUS.
    classification, evidence = filter_and_recalculate("PM2_Supporting,PM1,PP3,PM5 ; PM2,PM1,PP3,PM5")
    assert classification == "VUS"
    assert evidence == "PM2_Supporting,PM1,PM5 ; PM2,PM1,PM5"


def test_filter_and_recalculate_agreeing_records():
    assert filter_and_recalculate("BS1,BS2 ; BA1,BS3")[0] == "Benign"


def test_compute_updated_classifications_counts_multi_record_candidates():
    df = pd.DataFrame({"codes": ["PM2_Supporting,PM1,PM5 ; PM2,PM1,PM5|BS1,BS2 ; BA1", "PS1,PS2", ""]})
    result = compute_updated_classifications(df, "codes")
    assert (result.multi_record, result.disagreeing) == (2, 1)


def test_assertion_agreement_counts():
    evidence = pd.Series(
        [
            "PS1,PS2,PS3|BA1",  # Pathogenic agrees; Benign vs. asserted Likely Benign disagrees
            "PM2,PM1,PM5 ; PM2_Supporting,PM1,PM5",  # records LP and VUS, asserted LP and VUS
            "PM2|",  # VUS agrees (any case); second candidate has no erepo record
            "PS1,PS2",  # unknown assertion label disagrees
        ]
    )
    assertions = pd.Series(
        [
            "Pathogenic|Likely Benign",
            "Likely Pathogenic ; Uncertain Significance",
            "Uncertain significance|",
            "Conflicting",
        ]
    )
    result = compute_updated_classifications(
        pd.DataFrame({"codes": evidence, "assertion": assertions}), "codes", "assertion"
    )
    assert (result.agreeing, result.evaluated) == (3, 5)


def test_assertion_agreement_keeps_assay_and_predictor_evidence():
    # PS3 counts here: ClinGen's own assertion was made with it.
    result = recalculate_candidate("PS1,PS3", "Pathogenic")
    assert result.classification == "VUS"
    assert result.agrees_with_assertion is True


def test_filter_and_recalculate_strips_assay_and_predictor_evidence():
    classification, evidence = filter_and_recalculate("PM2,PS3,PP3,BP4")
    assert evidence == "PM2"
    assert classification == "VUS"


def test_filter_and_recalculate_recomputes_from_remaining_evidence():
    classification, evidence = filter_and_recalculate("PS1,PS2,PS3")
    assert evidence == "PS1,PS2"
    assert classification == "Pathogenic"


def test_filter_and_recalculate_empty_segment_is_empty():
    # No erepo record: left blank, not VUS, so it isn't mistaken for a
    # ClinGen-evaluated variant that recalculates to VUS.
    assert filter_and_recalculate("") == ("", "")


def test_filter_and_recalculate_all_evidence_removed_is_vus():
    assert filter_and_recalculate("PS3,BP4") == ("VUS", "")


def test_recalculate_row_aligns_pipe_delimited_candidates():
    classifications, evidence = recalculate_row("PS1,PS2|PS3,BP4|")
    assert classifications == "Pathogenic|VUS|"
    assert evidence == "PS1,PS2||"


def test_recalculate_row_empty_field_is_single_empty_candidate():
    assert recalculate_row("") == ("", "")


def test_recalculate_row_record_without_met_codes_is_vus():
    # ClinGen evaluated the first candidate but met no criteria; the second
    # has no erepo record.
    assert recalculate_row("|", "Uncertain Significance|") == ("VUS|", "|")


def test_recalculate_row_misaligned_assertion_raises_value_error():
    with pytest.raises(ValueError, match="different numbers"):
        recalculate_row("PM2|PS1", "Uncertain Significance")


def test_compute_updated_classifications_uses_assertion_column():
    df = pd.DataFrame({"codes": ["PS1,PS2", "", ""], "assertion": ["Pathogenic", "Uncertain Significance", ""]})
    classification, evidence, *_ = compute_updated_classifications(df, "codes", "assertion")
    assert list(classification) == ["Pathogenic", "VUS", ""]
    assert list(evidence) == ["PS1,PS2", "", ""]


def test_compute_updated_classifications_missing_assertion_column_raises_value_error():
    with pytest.raises(ValueError, match="assertion"):
        compute_updated_classifications(pd.DataFrame({"codes": ["PM2"]}), "codes", "assertion")


def test_assertion_agreement_record_without_met_codes_is_vus():
    assert recalculate_candidate("", "Uncertain Significance").agrees_with_assertion is True


def test_recalculate_candidate_without_assertion_has_no_agreement():
    assert recalculate_candidate("PS1,PS2").agrees_with_assertion is None


def test_compute_updated_classifications_missing_column_raises_value_error():
    df = pd.DataFrame({"other_col": ["PS1"]})
    with pytest.raises(ValueError, match="not found"):
        compute_updated_classifications(df, "clingen_evidence_repository.Applied Evidence Codes (Met)")


def test_compute_updated_classifications_adds_expected_series(tmp_path):
    df = pd.DataFrame(
        {
            "clingen_evidence_repository.Applied Evidence Codes (Met)": [
                "PS1,PS2,PS3",
                "PS3,BP4",
                "",
            ]
        }
    )
    classification, evidence, *_ = compute_updated_classifications(
        df, "clingen_evidence_repository.Applied Evidence Codes (Met)"
    )
    assert list(classification) == ["Pathogenic", "VUS", ""]
    assert list(evidence) == ["PS1,PS2", "", ""]


def test_main_cli_writes_expected_columns(tmp_path):
    input_path = tmp_path / "input.tsv"
    output_path = tmp_path / "output.tsv"
    pd.DataFrame(
        {
            "id": ["v1", "v2"],
            "clingen_evidence_repository.Applied Evidence Codes (Met)": [
                "PS1,PS2,PS3",
                "PS3,BP4",
            ],
            "clingen_evidence_repository.Assertion": [
                "Pathogenic",
                "Uncertain significance",
            ],
        }
    ).to_csv(input_path, sep="\t", index=False)

    runner = CliRunner()
    result = runner.invoke(main, [str(input_path), str(output_path)])

    assert result.exit_code == 0, result.output
    out = pd.read_csv(output_path, sep="\t", dtype=str, keep_default_na=False)
    assert list(out[CLASSIFICATION_COL]) == ["Pathogenic", "VUS"]
    assert list(out[EVIDENCE_COL]) == ["PS1,PS2", ""]
    assert "2 of 2 candidates with an erepo assertion (100.0%)" in result.output


def test_main_cli_missing_column_is_click_exception(tmp_path):
    input_path = tmp_path / "input.tsv"
    output_path = tmp_path / "output.tsv"
    pd.DataFrame({"id": ["v1"]}).to_csv(input_path, sep="\t", index=False)

    runner = CliRunner()
    result = runner.invoke(main, [str(input_path), str(output_path)])

    assert result.exit_code != 0
    assert "not found" in result.output


def test_main_cli_unrecognized_code_is_click_exception(tmp_path):
    input_path = tmp_path / "input.tsv"
    output_path = tmp_path / "output.tsv"
    pd.DataFrame(
        {
            "clingen_evidence_repository.Applied Evidence Codes (Met)": ["PM2,XX9"],
            "clingen_evidence_repository.Assertion": ["Likely Pathogenic"],
        }
    ).to_csv(input_path, sep="\t", index=False)

    result = CliRunner().invoke(main, [str(input_path), str(output_path)])

    assert result.exit_code != 0
    assert "XX9" in result.output
