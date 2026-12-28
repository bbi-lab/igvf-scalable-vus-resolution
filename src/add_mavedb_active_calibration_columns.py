#!/usr/bin/env python3
"""Choose the active MaveDB functional-classification calibration for each row.

`annotate_mavedb.py` (step 11 of the variant-annotation pipeline) writes up to
three sets of MaveDB calibration columns per row --
`mavedb.primary_calibration.*`, `mavedb.investigator_provided_calibration.*`,
and the optional `mavedb.requested_calibration.*` (only present when that step
was run with `--requested-calibrations-file`). This script picks one
calibration per row and copies its five fields (`urn`, `name`, `url`,
`functional_class_label`, `functional_classification`) into a single
`mavedb.active_calibration.*` column group, in this priority order:

\b
1. `mavedb.requested_calibration.urn` is non-empty -> use the requested
   calibration.
2. otherwise, `mavedb.primary_calibration.name` is one of
   `--preferred-primary-calibration-name` (default: "Fayer calibration",
   "Scott calibration") -> use the primary calibration.
3. anything else (including a blank primary-calibration name) -> use the
   investigator-provided calibration.

The `mavedb.requested_calibration.*` columns are optional: if entirely absent
from the input, every row falls through to steps 2/3 as if no calibration had
been requested for it.

With `--requested-calibrations-file` (the same `score_sets.tsv` passed to
step 11), two more rules apply, by each row's score set (the part of
`variant_urn` before "#"):

\b
- `requested_calibration_urn` is "none": the row gets no active calibration
  (all five columns blank), even if MaveDB has calibrations for it. Step 11
  logs a "not found" warning for such rows, which can be ignored.
- `requested_calibration_urn` is a calibration URN: every row of that score
  set must carry it in `mavedb.requested_calibration.urn`. Step 11 leaves
  that blank when the URN isn't among the score set's calibrations, and
  without this check the row would silently fall back to another
  calibration; instead the script stops with an error.

Ported from `add_mavedb_active_calibration_columns.sh` in the sibling
`variant-annotation` project.
"""

from pathlib import Path

import click
import pandas as pd

FIELDS = ("urn", "name", "url", "functional_class_label", "functional_classification")

DEFAULT_PRIMARY_PREFIX = "mavedb.primary_calibration"
DEFAULT_INVESTIGATOR_PREFIX = "mavedb.investigator_provided_calibration"
DEFAULT_REQUESTED_PREFIX = "mavedb.requested_calibration"
DEFAULT_OUTPUT_PREFIX = "mavedb.active_calibration"
DEFAULT_PREFERRED_PRIMARY_CALIBRATION_NAMES = ("Fayer calibration", "Scott calibration")


NO_CALIBRATION = "none"


def load_requested_calibrations(path):
    """Return `{score_set_urn: requested_calibration_urn}` from a score-sets TSV.

    Blank `requested_calibration_urn` values are omitted. Raises ValueError
    if either column is missing.
    """
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    missing = [col for col in ("score_set_urn", "requested_calibration_urn") if col not in table.columns]
    if missing:
        raise ValueError(f"{path} is missing column(s): {', '.join(missing)}")
    requested = table["requested_calibration_urn"].str.strip()
    keep = requested != ""
    return dict(zip(table.loc[keep, "score_set_urn"].str.strip(), requested[keep]))


def _prefixed_columns(prefix):
    return [f"{prefix}.{field}" for field in FIELDS]


def select_active_calibration(
    df,
    primary_prefix=DEFAULT_PRIMARY_PREFIX,
    investigator_prefix=DEFAULT_INVESTIGATOR_PREFIX,
    requested_prefix=DEFAULT_REQUESTED_PREFIX,
    output_prefix=DEFAULT_OUTPUT_PREFIX,
    preferred_primary_calibration_names=DEFAULT_PREFERRED_PRIMARY_CALIBRATION_NAMES,
    requested_calibrations=None,
    variant_urn_col="variant_urn",
):
    """Return `(active_calibration_df, source)` for `df`.

    `requested_calibrations` (see `load_requested_calibrations`) maps score
    set URNs to the calibration requested for them, or to "none" for no
    calibration; see the module docstring.

    `active_calibration_df` has one `{output_prefix}.{field}` column per
    `FIELDS` entry. `source` is a per-row Series of `"requested"`,
    `"primary"`, `"investigator_provided"`, or `"none"`, indicating which
    calibration was copied.

    Raises ValueError if any `primary_prefix.*`/`investigator_prefix.*`
    column is missing from `df`, or if only some of the `requested_prefix.*`
    columns are present.
    """
    primary_cols = _prefixed_columns(primary_prefix)
    investigator_cols = _prefixed_columns(investigator_prefix)
    requested_cols = _prefixed_columns(requested_prefix)

    missing_required = [col for col in primary_cols + investigator_cols if col not in df.columns]
    if missing_required:
        raise ValueError(f"input is missing required column(s): {', '.join(missing_required)}")

    requested_present = [col for col in requested_cols if col in df.columns]
    has_requested = len(requested_present) == len(requested_cols)
    if requested_present and not has_requested:
        missing = [col for col in requested_cols if col not in df.columns]
        raise ValueError(f"input has some but not all {requested_prefix}.* columns; missing: {', '.join(missing)}")

    no_calibration = pd.Series(False, index=df.index)
    if requested_calibrations:
        if variant_urn_col not in df.columns:
            raise ValueError(f"input is missing column {variant_urn_col!r}, needed to apply requested calibrations")
        score_set = df[variant_urn_col].str.split("#").str[0]
        pinned = score_set.map(requested_calibrations).fillna("")
        no_calibration = pinned.str.lower() == NO_CALIBRATION
        must_match = (pinned != "") & ~no_calibration
        if must_match.any():
            got = df[requested_cols[0]] if has_requested else pd.Series("", index=df.index)
            bad = must_match & (got != pinned)
            if bad.any():
                bad_sets = ", ".join(sorted(f"{s} ({u})" for s, u in set(zip(score_set[bad], pinned[bad]))))
                raise ValueError(
                    f"{int(bad.sum())} row(s) lack the requested calibration for score set(s): {bad_sets}. "
                    "Check that each URN is among the score set's MaveDB calibrations."
                )

    if has_requested:
        use_requested = df[requested_cols[0]].str.len().gt(0)
    else:
        use_requested = pd.Series(False, index=df.index)
    use_primary = (~use_requested) & df[primary_cols[1]].isin(list(preferred_primary_calibration_names))

    source = pd.Series("investigator_provided", index=df.index)
    source.loc[use_primary] = "primary"
    source.loc[use_requested] = "requested"
    source.loc[no_calibration] = NO_CALIBRATION

    active = pd.DataFrame(index=df.index)
    for field, primary_col, investigator_col in zip(FIELDS, primary_cols, investigator_cols):
        values = df[investigator_col].where(~use_primary, df[primary_col])
        if has_requested:
            requested_col = f"{requested_prefix}.{field}"
            values = values.where(~use_requested, df[requested_col])
        active[f"{output_prefix}.{field}"] = values.where(~no_calibration, "")

    return active, source


@click.command(help=__doc__)
@click.argument("input", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.argument("output", type=click.Path(dir_okay=False, path_type=Path))
@click.option(
    "--primary-prefix",
    default=DEFAULT_PRIMARY_PREFIX,
    show_default=True,
    help="Column prefix for the primary-calibration columns",
)
@click.option(
    "--investigator-prefix",
    default=DEFAULT_INVESTIGATOR_PREFIX,
    show_default=True,
    help="Column prefix for the investigator-provided-calibration columns",
)
@click.option(
    "--requested-prefix",
    default=DEFAULT_REQUESTED_PREFIX,
    show_default=True,
    help="Column prefix for the optional requested-calibration columns",
)
@click.option(
    "--output-prefix",
    default=DEFAULT_OUTPUT_PREFIX,
    show_default=True,
    help="Column prefix for the five active-calibration columns this script writes",
)
@click.option(
    "--preferred-primary-calibration-name",
    "preferred_primary_calibration_names",
    multiple=True,
    default=DEFAULT_PREFERRED_PRIMARY_CALIBRATION_NAMES,
    show_default=True,
    help="Primary-calibration name preferred over the investigator-provided calibration when no "
    "calibration was requested for a row; repeatable for more than one name",
)
@click.option(
    "--requested-calibrations-file",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Score-sets TSV with score_set_urn and requested_calibration_urn columns (the file step 11 "
    "reads): enforces each requested URN, and gives score sets marked 'none' no active calibration",
)
def main(
    input,
    output,
    primary_prefix,
    investigator_prefix,
    requested_prefix,
    output_prefix,
    preferred_primary_calibration_names,
    requested_calibrations_file,
):
    df = pd.read_csv(input, sep="\t", dtype=str, keep_default_na=False, engine="c")

    try:
        requested_calibrations = (
            load_requested_calibrations(requested_calibrations_file) if requested_calibrations_file else None
        )
        active, source = select_active_calibration(
            df,
            primary_prefix=primary_prefix,
            investigator_prefix=investigator_prefix,
            requested_prefix=requested_prefix,
            output_prefix=output_prefix,
            preferred_primary_calibration_names=preferred_primary_calibration_names,
            requested_calibrations=requested_calibrations,
        )
    except ValueError as exc:
        raise click.ClickException(str(exc)) from exc

    df[active.columns] = active

    click.echo(f"Selected an active calibration for {len(df)} row(s).")
    click.echo("By calibration source:")
    for source_name, count in source.value_counts().sort_index().items():
        click.echo(f"  {source_name}: {count}")

    df.to_csv(output, sep="\t", index=False)


if __name__ == "__main__":
    main()
