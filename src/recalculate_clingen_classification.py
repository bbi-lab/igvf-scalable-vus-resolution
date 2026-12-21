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

Evidence codes are combined by one of two methods, chosen with --method:

\b
- points (default): the point-based system of Tavtigian et al. 2020, which ClinGen's
  Sequence Variant Interpretation working group recommends. Supporting,
  moderate, strong and very strong evidence score 1, 2, 4 and 8 points,
  positive for pathogenic and negative for benign; the record's total sets
  the classification (Pathogenic >= 10, Likely Pathogenic 6 to 9, VUS 0 to
  5, Likely Benign -1 to -6, Benign <= -7). BA1 stays stand-alone Benign.
- richards: the ACMG/AMP combining rules of Richards et al. 2015 (Table 5).

Both replace the `classify_acmg` originally ported from
notebooks/analysis/Integrated_variant_effect_dataset_pipeline.ipynb, which
deviated from Richards' rules (see docs/clingen_control_recalculation.md).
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

By default (--require-determinate-assertion), only candidates ClinGen
itself classified as Pathogenic, Likely Pathogenic, Likely Benign or Benign
can come out determinate: a candidate with an "Uncertain Significance" erepo
assertion is VUS whatever its remaining evidence gives, so removing assay
and predictor evidence can't turn a ClinGen VUS into a control.
--no-require-determinate-assertion classifies every candidate from its
remaining evidence alone.

The library functions below keep their own defaults (method="richards",
require_determinate=False); only the command line defaults to points with
determinate assertions required.

Unrecognized evidence codes, or a criterion applied twice in one record,
stop the script with an error rather than being silently ignored.
"""

from pathlib import Path
from typing import NamedTuple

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

# Point values for each strength (Tavtigian et al. 2020, Table 2), and the
# lowest total each classification needs: Pathogenic >= 10, Likely
# Pathogenic 6 to 9, VUS 0 to 5, Likely Benign -1 to -6, Benign <= -7.
# Benign evidence scores negative points. BA1 has no points: it is
# stand-alone.
STRENGTH_POINTS = {"Supporting": 1, "Moderate": 2, "Strong": 4, "Very_Strong": 8}
POINT_THRESHOLDS = [
    (10, "Pathogenic"),
    (6, "Likely Pathogenic"),
    (0, "VUS"),
    (-6, "Likely Benign"),
]

RICHARDS = "richards"
POINTS = "points"
METHODS = (RICHARDS, POINTS)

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


def evidence_points(counts):
    """Tavtigian et al. 2020: total points for counts keyed by `(direction, strength)`.

    BA1 (strength "Standalone") scores no points; `_points_class` handles it.
    """
    return sum(
        n * STRENGTH_POINTS[strength] * (1 if direction == "Pathogenic" else -1)
        for (direction, strength), n in counts.items()
        if strength in STRENGTH_POINTS
    )


def _points_class(counts):
    """Tavtigian et al. 2020: classification from the record's point total.

    BA1 is stand-alone Benign whatever the other evidence, as in Tavtigian,
    which leaves it outside the point scale. Pathogenic and benign points
    offset each other, so contradictory evidence lands wherever its total
    falls rather than being forced to VUS as in `_richards_class`.
    """
    if counts.get(("Benign", "Standalone")):
        return "Benign"
    points = evidence_points(counts)
    for threshold, classification in POINT_THRESHOLDS:
        if points >= threshold:
            return classification
    return "Benign"


def _richards_class(counts):
    """Richards et al. 2015, Table 5: classification from strength counts.

    If the pathogenic and benign evidence each meet a classification on
    their own, the evidence is contradictory and the result is VUS.
    """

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


_CLASSIFIERS = {RICHARDS: _richards_class, POINTS: _points_class}


def classify_acmg(evidence_codes, method=RICHARDS):
    """Combine one record's ACMG/AMP evidence codes into a classification.

    `method` is "richards" (Richards et al. 2015, Table 5; see
    `_richards_class`) or "points" (Tavtigian et al. 2020; see
    `_points_class`). Each criterion counts once at the strength it was
    applied. See docs/clingen_control_recalculation.md for how the
    Richards method differs from the notebook implementation it replaces.

    Raises ValueError for an unrecognized code or method, or if the same
    criterion is applied more than once.
    """
    return _classify_parsed([(code, parse_evidence_code(code)) for code in evidence_codes], method)


def _strength_counts(record):
    """Count a parsed record's criteria by `(direction, strength)`.

    Raises ValueError if the same criterion is applied more than once.
    """
    counts = {}
    seen = set()
    for _, (criterion, direction, strength) in record:
        if criterion in seen:
            codes = [code for code, _ in record]
            raise ValueError(f"Criterion {criterion} applied more than once in {codes!r}")
        seen.add(criterion)
        counts[(direction, strength)] = counts.get((direction, strength), 0) + 1
    return counts


def _classify_parsed(record, method=RICHARDS):
    """`classify_acmg` for a record of `(code, parse_evidence_code(code))` pairs."""
    if method not in _CLASSIFIERS:
        raise ValueError(f"Unknown classification method {method!r}; expected one of {METHODS}")
    return _CLASSIFIERS[method](_strength_counts(record))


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


class CandidateResult(NamedTuple):
    """One DNA candidate's recalculation (see `recalculate_candidate`)."""

    classification: str
    evidence: str
    record_classifications: tuple
    agrees_with_assertion: bool | None
    vus_assertion_override: bool = False


def recalculate_candidate(evidence_segment, assertion_segment=None, method=RICHARDS, require_determinate=False):
    """Strip assay and predictor evidence and recompute one candidate's classification.

    Takes one DNA candidate's evidence-codes segment and, optionally, its
    erepo Assertion segment. Each erepo record in the segment is classified
    separately (codes from different records are never pooled, since that
    could count a criterion twice or mix criteria applied for different
    diseases). If the records agree, that is the classification; if they
    disagree, it is VUS. The returned evidence lists each record's
    remaining codes, records separated by " ; ".

    A segment with no evidence codes is VUS if the candidate has an erepo
    record (ClinGen evaluated it but met no criteria) and blank if it has
    none, so an unmatched candidate can't be mistaken for one that
    recalculates to VUS. A non-empty `assertion_segment` marks a record;
    without one, a non-empty evidence segment does.

    `record_classifications` holds each record's recalculated
    classification. `agrees_with_assertion` checks the combining rules:
    whether the records, classified with nothing stripped, give the same
    set of classifications as ClinGen's assertions (None if there is no
    assertion to compare with). `method` is passed to `classify_acmg`.

    With `require_determinate`, a candidate whose erepo assertions include
    "Uncertain Significance" is VUS whatever its remaining evidence gives;
    `vus_assertion_override` is True when this changed the result. The
    erepo pipeline collapses identical assertions, so they can't be matched
    to records one by one: any VUS assertion applies to the whole candidate.

    Raises ValueError if `require_determinate` is set without an
    `assertion_segment`.
    """
    if require_determinate and assertion_segment is None:
        raise ValueError("require_determinate needs the candidate's erepo assertion")
    records = [[(code, parse_evidence_code(code)) for code in codes] for codes in records_in_segment(evidence_segment)]
    remaining = [
        [(code, parsed) for code, parsed in record if parsed[0] not in ASSAY_AND_PREDICTOR_CRITERIA]
        for record in records
    ]
    classifications = tuple(_classify_parsed(record, method) for record in remaining)

    if assertion_segment is None:
        has_record = bool(evidence_segment.strip())
        assertions = set()
    else:
        assertions = {ASSERTION_LABELS.get(a.lower(), a) for a in _record_strings(assertion_segment)}
        has_record = bool(assertions)

    if not classifications:
        classification = "VUS" if has_record else ""
    else:
        classification = classifications[0] if len(set(classifications)) == 1 else "VUS"

    override = require_determinate and "VUS" in assertions and classification not in ("", "VUS")
    if override:
        classification = "VUS"

    agrees = None
    if assertions:
        unstripped = {_classify_parsed(record, method) for record in records}
        agrees = (unstripped or {"VUS"}) == assertions

    evidence = " ; ".join(",".join(code for code, _ in record) for record in remaining)
    return CandidateResult(classification, evidence, classifications, agrees, override)


def filter_and_recalculate(evidence_segment, assertion_segment=None, method=RICHARDS, require_determinate=False):
    """Return `(updated_classification, updated_evidence_codes)` for one candidate.

    See `recalculate_candidate`.
    """
    return recalculate_candidate(evidence_segment, assertion_segment, method, require_determinate)[:2]


def recalculate_row_candidates(evidence_field, assertion_field=None, method=RICHARDS, require_determinate=False):
    """Return a `CandidateResult` per "|"-delimited DNA candidate in a row.

    `assertion_field` is the row's erepo Assertion value, aligned with
    `evidence_field` one segment per candidate. `method` and
    `require_determinate` are passed to `recalculate_candidate`.

    Raises ValueError if the two fields have different numbers of segments.
    """
    segments = evidence_field.split("|")
    if assertion_field is None:
        assertions = [None] * len(segments)
    else:
        assertions = assertion_field.split("|")
        if len(assertions) != len(segments):
            raise ValueError(
                f"Evidence codes {evidence_field!r} and assertion {assertion_field!r} "
                "have different numbers of '|'-delimited candidates"
            )
    return [
        recalculate_candidate(segment, assertion, method, require_determinate)
        for segment, assertion in zip(segments, assertions)
    ]


def recalculate_row(evidence_field, assertion_field=None, method=RICHARDS, require_determinate=False):
    """Return a row's `("|"-joined classifications, "|"-joined evidence)`."""
    results = recalculate_row_candidates(evidence_field, assertion_field, method, require_determinate)
    return "|".join(r.classification for r in results), "|".join(r.evidence for r in results)


class Recalculation(NamedTuple):
    """`compute_updated_classifications` output: the two new columns, plus
    candidate counts for the stdout report."""

    classification: pd.Series
    evidence: pd.Series
    multi_record: int  # candidates matched by more than one erepo record
    disagreeing: int  # of those, records disagreeing after recalculation (set to VUS)
    agreeing: int  # candidates whose unstripped evidence gives ClinGen's assertion
    evaluated: int  # candidates with an assertion to compare with
    vus_assertion_overrides: int = 0  # determinate candidates set to VUS for a ClinGen VUS assertion


def compute_updated_classifications(
    df, evidence_codes_col, assertion_col=None, method=RICHARDS, require_determinate=False
):
    """Recalculate every row of `df` in one pass; return a `Recalculation`.

    `assertion_col`, if given, tells candidates with an erepo record but no
    met evidence codes (VUS) from candidates with no record (blank), and
    feeds the agreement counts (which are 0 without it). `method` and
    `require_determinate` are passed to `recalculate_candidate`.

    Raises ValueError if a named column isn't present in `df`, for an
    unknown `method`, or if `require_determinate` is set without
    `assertion_col`.
    """
    if method not in METHODS:
        raise ValueError(f"Unknown classification method {method!r}; expected one of {METHODS}")
    if require_determinate and assertion_col is None:
        raise ValueError("require_determinate needs an assertion column")
    for col in (evidence_codes_col, assertion_col):
        if col is not None and col not in df.columns:
            raise ValueError(f"Column {col!r} not found in input")

    assertions = df[assertion_col] if assertion_col is not None else [None] * len(df)
    classifications, evidence = [], []
    multi_record = disagreeing = agreeing = evaluated = overrides = 0
    for evidence_field, assertion_field in zip(df[evidence_codes_col], assertions):
        results = recalculate_row_candidates(evidence_field, assertion_field, method, require_determinate)
        classifications.append("|".join(r.classification for r in results))
        evidence.append("|".join(r.evidence for r in results))
        for r in results:
            if len(r.record_classifications) > 1:
                multi_record += 1
                disagreeing += len(set(r.record_classifications)) > 1
            if r.agrees_with_assertion is not None:
                evaluated += 1
                agreeing += r.agrees_with_assertion
            overrides += r.vus_assertion_override

    return Recalculation(
        pd.Series(classifications, index=df.index, dtype=object),
        pd.Series(evidence, index=df.index, dtype=object),
        multi_record,
        disagreeing,
        agreeing,
        evaluated,
        overrides,
    )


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
@click.option(
    "--method",
    type=click.Choice(METHODS),
    default=POINTS,
    show_default=True,
    help=(
        "How to combine evidence codes: 'richards' (Richards et al. 2015 rules) or "
        "'points' (Tavtigian et al. 2020 point system)"
    ),
)
@click.option(
    "--require-determinate-assertion/--no-require-determinate-assertion",
    default=True,
    show_default=True,
    help=(
        "Only candidates ClinGen classified as P, LP, LB or B can come out determinate; a candidate whose "
        "erepo assertion is Uncertain Significance stays VUS. The --no- form classifies every candidate "
        "from its remaining evidence alone"
    ),
)
def main(input, output, evidence_codes_col, classification_col, method, require_determinate_assertion):
    df = pd.read_csv(input, sep="\t", dtype=str, keep_default_na=False, engine="c")

    try:
        result = compute_updated_classifications(
            df, evidence_codes_col, classification_col, method, require_determinate_assertion
        )
    except ValueError as exc:
        raise click.ClickException(str(exc)) from exc
    df[CLASSIFICATION_COL], df[EVIDENCE_COL] = result.classification, result.evidence

    method_name = {RICHARDS: "Richards et al. 2015 rules", POINTS: "Tavtigian et al. 2020 points"}[method]
    click.echo(f"Recalculated ClinGen classification for {len(df)} row(s), with {method_name}.")
    click.echo(
        f"Candidates matched by more than one erepo record: {result.multi_record} "
        f"({result.disagreeing} with disagreeing recalculated classifications, set to VUS)."
    )

    if require_determinate_assertion:
        click.echo(
            f"Candidates with a ClinGen VUS assertion kept as VUS although their remaining evidence is "
            f"determinate: {result.vus_assertion_overrides}."
        )

    percent = f" ({result.agreeing / result.evaluated:.1%})" if result.evaluated else ""
    click.echo(
        f"Check: with all evidence kept, {result.agreeing} of {result.evaluated} candidates with an erepo "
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
