#!/usr/bin/env python3
"""Recalculate ClinGen Evidence Repository classifications without assay or predictor evidence.

Adds two columns to a CVFG variants TSV, recomputing each row's ClinGen
Evidence Repository (erepo) classification after discarding PS3/BS3
(functional-assay) and PP3/BP4 (computational predictor) evidence, at any
strength (_Supporting/_Moderate/_Strong/_Very_Strong), so the result
reflects clinical/population evidence only:

\b
- Updated_Classification_ClinGen_repo: ACMG/AMP classification recomputed
  from the remaining evidence codes.
- Updated_Evidence Codes_ClinGen_repo: the remaining evidence codes
  themselves (comma-separated), i.e. what the classification above was
  computed from.

Evidence codes are combined with the ACMG/AMP rules of Richards et al. 2015
(Table 5). This replaces the `classify_acmg` originally ported from
notebooks/analysis/Integrated_variant_effect_dataset_pipeline.ipynb, which
deviated from those rules (see docs/clingen_reclassification_ba1_bug.md).
That notebook worked from a single flat erepo dump (one row per
classification, evidence codes as one comma-separated string). The
variant-annotation pipeline's `annotate_erepo.py` instead produces a
pipe-delimited `clingen_evidence_repository.Applied Evidence Codes (Met)`
column, aligned one segment per `mapped_hgvs_c` DNA candidate (same
convention as this project's own `flag_variants.py`); this script
recalculates each candidate's segment independently and re-joins the two
results with "|" in the same order. When a segment holds evidence from more
than one matching erepo record, each record is classified separately; if
the records disagree, the candidate is VUS. A candidate with no erepo
record is left blank.

Unrecognized evidence codes, or a criterion applied twice in one record,
stop the script with an error rather than being silently ignored.
"""

from pathlib import Path

import click
import pandas as pd

DEFAULT_EVIDENCE_CODES_COL = "clingen_evidence_repository.Applied Evidence Codes (Met)"
DEFAULT_ORIGINAL_CLASSIFICATION_COL = "clingen_evidence_repository.Assertion"
CLASSIFICATION_COL = "Updated_Classification_ClinGen_repo"
EVIDENCE_COL = "Updated_Evidence Codes_ClinGen_repo"
NO_MATCH_LABEL = "(no erepo match)"


# ACMG/AMP criteria (Richards et al. 2015, Tables 3-4) -> (direction, default
# strength). A code may carry a strength suffix ("PM2_Supporting",
# "PS2_Very") that overrides the default; see `parse_evidence_code`.
CRITERIA = {
    "PVS1": ("Pathogenic", "Very_Strong"),
    **{f"PS{i}": ("Pathogenic", "Strong") for i in range(1, 5)},
    **{f"PM{i}": ("Pathogenic", "Moderate") for i in range(1, 7)},
    **{f"PP{i}": ("Pathogenic", "Supporting") for i in range(1, 6)},
    "BA1": ("Benign", "Standalone"),
    **{f"BS{i}": ("Benign", "Strong") for i in range(1, 5)},
    **{f"BP{i}": ("Benign", "Supporting") for i in range(1, 8)},
}

# Strength suffixes as they appear in erepo "Applied Evidence Codes (Met)".
STRENGTH_SUFFIXES = {
    "Supporting": "Supporting",
    "Moderate": "Moderate",
    "Strong": "Strong",
    "Very": "Very_Strong",
    "Very Strong": "Very_Strong",
    "Very_Strong": "Very_Strong",
}

# Individual malformed codes in the erepo export, mapped to what the record's
# own "Summary of interpretation" says was applied.
CODE_CORRECTIONS = {
    # CA025261 (BRCA2 c.7759C>T, ENIGMA VCEP): summary says "BP5_Very strong met".
    "BP5_Stand": "BP5_Very",
}

# erepo "Assertion" values, lower-cased, -> `classify_acmg` classifications,
# for the report's agreement check.
ASSERTION_LABELS = {
    "pathogenic": "Pathogenic",
    "likely pathogenic": "Likely Pathogenic",
    "uncertain significance": "VUS",
    "likely benign": "Likely Benign",
    "benign": "Benign",
}

# Criteria for functional-assay (PS3/BS3) and computational predictor
# (PP3/BP4) evidence, stripped at any strength before reclassifying.
ASSAY_AND_PREDICTOR_CRITERIA = {"PS3", "BS3", "PP3", "BP4"}


def parse_evidence_code(code):
    """Return `(criterion, direction, strength)` for one evidence code.

    Raises ValueError for a code that isn't an ACMG/AMP criterion, or that
    has an unrecognized strength suffix, so new spellings in the erepo export
    fail loudly instead of being silently ignored.
    """
    code = CODE_CORRECTIONS.get(code, code)
    criterion, _, suffix = code.partition("_")
    if criterion not in CRITERIA:
        raise ValueError(f"Unrecognized ACMG/AMP evidence code {code!r}")
    direction, strength = CRITERIA[criterion]
    if suffix:
        if criterion == "BA1" or suffix not in STRENGTH_SUFFIXES:
            raise ValueError(f"Unrecognized strength in ACMG/AMP evidence code {code!r}")
        strength = STRENGTH_SUFFIXES[suffix]
    return criterion, direction, strength


def _pathogenic_class(pvs, ps, pm, pp):
    """Richards et al. 2015, Table 5: Pathogenic / Likely Pathogenic rules."""
    if (
        (pvs >= 1 and (ps >= 1 or pm >= 2 or (pm >= 1 and pp >= 1) or pp >= 2))
        or pvs >= 2
        or ps >= 2
        or (ps >= 1 and (pm >= 3 or (pm >= 2 and pp >= 2) or (pm >= 1 and pp >= 4)))
    ):
        return "Pathogenic"
    if (
        (pvs >= 1 and pm >= 1)
        or (ps >= 1 and pm >= 1)
        or (ps >= 1 and pp >= 2)
        or pm >= 3
        or (pm >= 2 and pp >= 2)
        or (pm >= 1 and pp >= 4)
    ):
        return "Likely Pathogenic"
    return None


def _benign_class(ba, bvs, bs, bm, bp):
    """Richards et al. 2015, Table 5: Benign / Likely Benign rules.

    Richards has no very strong or moderate benign strength. Very strong
    benign evidence (e.g. BP5_Very, used by ENIGMA for multifactorial
    likelihood ratios) is treated as stand-alone. Moderate benign evidence
    counts like supporting evidence: it can reach Likely Benign but never
    upgrades a call to Benign.
    """
    if ba >= 1 or bvs >= 1 or bs >= 2:
        return "Benign"
    if (bs >= 1 and bp + bm >= 1) or bp + bm >= 2:
        return "Likely Benign"
    return None


def classify_acmg(evidence_codes):
    """Combine one record's ACMG/AMP evidence codes into a classification.

    Implements the combining rules of Richards et al. 2015 (Table 5). Each
    criterion counts once at the strength it was applied. If the pathogenic
    and benign evidence each meet a classification on their own, the
    evidence is contradictory and the result is VUS. See
    docs/clingen_reclassification_ba1_bug.md for how this differs from the
    notebook implementation it replaces.

    Raises ValueError for an unrecognized code, or if the same criterion is
    applied more than once.
    """
    counts = {}
    seen = set()
    for code in evidence_codes:
        criterion, direction, strength = parse_evidence_code(code)
        if criterion in seen:
            raise ValueError(f"Criterion {criterion} applied more than once in {evidence_codes!r}")
        seen.add(criterion)
        counts[(direction, strength)] = counts.get((direction, strength), 0) + 1

    def n(direction, strength):
        return counts.get((direction, strength), 0)

    pathogenic = _pathogenic_class(
        n("Pathogenic", "Very_Strong"),
        n("Pathogenic", "Strong"),
        n("Pathogenic", "Moderate"),
        n("Pathogenic", "Supporting"),
    )
    benign = _benign_class(
        n("Benign", "Standalone"),
        n("Benign", "Very_Strong"),
        n("Benign", "Strong"),
        n("Benign", "Moderate"),
        n("Benign", "Supporting"),
    )
    if pathogenic and benign:
        return "VUS"
    return pathogenic or benign or "VUS"


def _record_strings(segment):
    """Split a segment into its erepo records' strings (see `records_in_segment`)."""
    return [record.strip() for record in segment.replace(" | ", ";").split(";") if record.strip()]


def records_in_segment(segment):
    """Split one DNA candidate's evidence segment into per-record code lists.

    A segment is normally one comma-separated list of codes from a single
    erepo record (e.g. "PM2,PP3"). When several erepo records match the same
    candidate, `annotate_erepo.py` joins them with " | ", and its
    pipe-sanitizing then rewrites that separator to " ; " (e.g.
    "PM2_Supporting,PM1 ; PM2,PM1"). Both separators are accepted. Exact
    duplicate records are collapsed.
    """
    records = []
    for record in _record_strings(segment):
        codes = [code.strip() for code in record.split(",") if code.strip()]
        if codes and codes not in records:
            records.append(codes)
    return records


def filter_and_recalculate(evidence_segment, has_record=None):
    """Strip assay and predictor evidence and recompute the ACMG classification.

    Takes one DNA candidate's evidence-codes segment and returns
    `(updated_classification, updated_evidence_codes)`. Each erepo record in
    the segment is classified separately (codes from different records are
    never pooled, since that could count a criterion twice or mix criteria
    applied for different diseases). If the records agree, that is the
    classification; if they disagree, it is VUS. The returned evidence lists
    each record's remaining codes, records separated by " ; ".

    A segment with no evidence codes is VUS if the candidate has an erepo
    record (`has_record`; ClinGen evaluated it but met no criteria) and
    `("", "")` if it has none, so an unmatched candidate can't be mistaken
    for one that recalculates to VUS. `has_record` defaults to whether the
    segment is non-empty.
    """
    if has_record is None:
        has_record = bool(evidence_segment.strip())
    remaining, classifications = recalculate_records(evidence_segment)
    if not classifications:
        return ("VUS" if has_record else ""), ""
    classification = classifications[0] if len(set(classifications)) == 1 else "VUS"
    return classification, " ; ".join(",".join(codes) for codes in remaining)


def recalculate_records(evidence_segment, strip=True):
    """Return `(remaining_codes, classifications)`, one entry per erepo record.

    `remaining_codes[i]` is record i's codes with assay and predictor
    evidence stripped (kept if `strip` is False); `classifications[i]` is
    `classify_acmg` of those codes.
    """
    remaining = [
        [code for code in codes if not strip or parse_evidence_code(code)[0] not in ASSAY_AND_PREDICTOR_CRITERIA]
        for codes in records_in_segment(evidence_segment)
    ]
    return remaining, [classify_acmg(codes) for codes in remaining]


def multi_record_candidates(evidence_series):
    """Return `(multi_record, disagreeing)` candidate counts for the report.

    `multi_record` counts DNA candidates matched by more than one distinct
    erepo record; `disagreeing` counts those whose records' recalculated
    classifications differ (and so were set to VUS).
    """
    multi_record = disagreeing = 0
    for field in evidence_series:
        for segment in field.split("|") if field else []:
            _, classifications = recalculate_records(segment)
            if len(classifications) > 1:
                multi_record += 1
                disagreeing += len(set(classifications)) > 1
    return multi_record, disagreeing


def assertion_agreement(evidence_series, assertion_series):
    """Return `(agreeing, evaluated)` candidate counts for the report.

    A check on `classify_acmg`: for each DNA candidate with an erepo
    assertion (`evaluated`), classify each record's evidence with nothing
    stripped and count the candidate as `agreeing` if the set of record
    classifications equals the set of ClinGen's own assertions. Assertion
    values not in `ASSERTION_LABELS` count as disagreeing.
    """
    agreeing = evaluated = 0
    for evidence_field, assertion_field in zip(evidence_series, assertion_series):
        for segment, assertion in zip(evidence_field.split("|"), assertion_field.split("|")):
            assertions = {ASSERTION_LABELS.get(a.lower(), a) for a in _record_strings(assertion)}
            if not assertions:
                continue
            evaluated += 1
            _, classifications = recalculate_records(segment, strip=False)
            agreeing += (set(classifications) or {"VUS"}) == assertions
    return agreeing, evaluated


def recalculate_row(evidence_field, assertion_field=None):
    """Apply `filter_and_recalculate` to each "|"-delimited DNA candidate.

    `assertion_field` is the row's erepo Assertion value, aligned with
    `evidence_field` one segment per candidate; a non-empty assertion
    segment marks a candidate as having an erepo record. Without it, a
    candidate has a record if its evidence segment is non-empty.

    Raises ValueError if the two fields have different numbers of segments.
    """
    segments = evidence_field.split("|")
    if assertion_field is None:
        has_records = [None] * len(segments)
    else:
        assertions = assertion_field.split("|")
        if len(assertions) != len(segments):
            raise ValueError(
                f"Evidence codes {evidence_field!r} and assertion {assertion_field!r} "
                "have different numbers of '|'-delimited candidates"
            )
        has_records = [bool(assertion.strip()) for assertion in assertions]
    classifications, evidence = zip(
        *(filter_and_recalculate(segment, has_record) for segment, has_record in zip(segments, has_records))
    )
    return "|".join(classifications), "|".join(evidence)


def compute_updated_classifications(df, evidence_codes_col, assertion_col=None):
    """Return (classification_series, evidence_series) for `df`.

    `assertion_col`, if given, tells candidates with an erepo record but no
    met evidence codes (VUS) from candidates with no record (blank); see
    `recalculate_row`.

    Raises ValueError if a named column isn't present in `df`.
    """
    for col in (evidence_codes_col, assertion_col):
        if col is not None and col not in df.columns:
            raise ValueError(f"Column {col!r} not found in input")

    assertions = df[assertion_col] if assertion_col is not None else [None] * len(df)
    results = [recalculate_row(evidence, assertion) for evidence, assertion in zip(df[evidence_codes_col], assertions)]
    classification = pd.Series([r[0] for r in results], index=df.index, dtype=object)
    evidence = pd.Series([r[1] for r in results], index=df.index, dtype=object)
    return classification, evidence


def classification_counts(series, empty_label=None):
    """Count per-candidate classifications in a "|"-delimited column.

    Splits each row on "|" (one value per `mapped_hgvs_c` DNA candidate,
    same convention as `recalculate_row`) and counts across all rows and
    candidates. `empty_label` replaces empty segments in the count (e.g. a
    candidate with no erepo match) with a readable placeholder.
    """
    values = series.apply(lambda v: v.split("|")).explode()
    if empty_label is not None:
        values = values.replace("", empty_label)
    return values.value_counts()


@click.command(help=__doc__)
@click.argument("input", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.argument("output", type=click.Path(dir_okay=False, path_type=Path))
@click.option(
    "--evidence-codes-col",
    default=DEFAULT_EVIDENCE_CODES_COL,
    show_default=True,
    help="Column with pipe-delimited erepo 'Applied Evidence Codes (Met)' values",
)
@click.option(
    "--classification-col",
    default=DEFAULT_ORIGINAL_CLASSIFICATION_COL,
    show_default=True,
    help=(
        "Column with the unmodified erepo classification: marks which candidates have an erepo record, "
        "and feeds the stdout report's agreement check and before/after breakdown"
    ),
)
def main(input, output, evidence_codes_col, classification_col):
    df = pd.read_csv(input, sep="\t", dtype=str, keep_default_na=False, engine="c")

    try:
        df[CLASSIFICATION_COL], df[EVIDENCE_COL] = compute_updated_classifications(
            df, evidence_codes_col, classification_col
        )
    except ValueError as exc:
        raise click.ClickException(str(exc)) from exc

    click.echo(f"Recalculated ClinGen classification for {len(df)} row(s).")
    multi_record, disagreeing = multi_record_candidates(df[evidence_codes_col])
    click.echo(
        f"Candidates matched by more than one erepo record: {multi_record} "
        f"({disagreeing} with disagreeing recalculated classifications, set to VUS)."
    )

    agreeing, evaluated = assertion_agreement(df[evidence_codes_col], df[classification_col])
    percent = f" ({agreeing / evaluated:.1%})" if evaluated else ""
    click.echo(
        f"Check: with all evidence kept, {agreeing} of {evaluated} candidates with an erepo "
        f"assertion{percent} recalculate to ClinGen's own classification."
    )

    click.echo("By recalculated classification (assay and predictor evidence excluded):")
    for classification, count in (
        classification_counts(df[CLASSIFICATION_COL], empty_label=NO_MATCH_LABEL).sort_index().items()
    ):
        click.echo(f"  {classification}: {count}")

    click.echo(f"By unmodified classification ({classification_col}):")
    for classification, count in (
        classification_counts(df[classification_col], empty_label=NO_MATCH_LABEL).sort_index().items()
    ):
        click.echo(f"  {classification}: {count}")

    df.to_csv(output, sep="\t", index=False)


if __name__ == "__main__":
    main()
