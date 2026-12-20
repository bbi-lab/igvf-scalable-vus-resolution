# Shared loader for the biobank-cohort odds-ratio table used by Figure 2i,
# Figure 6b, and Extended Data Figure 2. The table is IGVF Data Portal file
# IGVFFI5542XRSO (data/input/biobank/IGVFFI5542XRSO.tsv.gz -- see
# docs/biobank_analysis.md), which uses a different column layout and
# vocabulary than the superseded IGVFFI3804AVJR.csv.gz those three scripts
# were originally written against. This function translates it back to that
# original schema (Dataset, Gene, Classifier, Classification, LogOR,
# LogOR_LI, LogOR_UI, `Cases with variants`), so none of the scripts needed
# to change beyond the read_csv() -> load_biobank_or_table() call itself.
#
# Expects the caller to have already loaded: dplyr, readr.

# Renames `x` wherever it matches a name in `map`, leaving everything else
# untouched -- unlike dplyr::recode(), this doesn't require every input
# value to be enumerated up front.
rename_vocab <- function(x, map) {
  matched <- match(x, names(map))
  dplyr::if_else(is.na(matched), x, unname(map[matched]))
}

# Parses a `Carrier cases`/`Carrier controls` string into a count, treating
# a privacy-censored "<= 20" as exactly 20 (the censoring threshold, and the
# most defensible single-number estimate without the real value). Only for
# descriptive display (e.g. sample-size annotations) -- never for filtering
# or statistics, where that approximation would be inappropriate.
parse_censored_count <- function(x) {
  as.integer(stringr::str_remove(x, '^.*\\s'))
}

# Whether a `Carrier cases`/`Carrier controls` string is itself the
# privacy-censored "<= 20" rather than an exact count -- lets a caller that
# needs to know (e.g. to show "<= N" instead of a bare number) distinguish
# the two cases that parse_censored_count() above deliberately collapses.
is_censored_count <- function(x) {
  stringr::str_detect(x, '^\\s*≤')
}

# By default this restricts to the unbroken-down "All" row per Dataset/
# Gene/Classifier/Classification, reproducing the one row per bin the
# original file had. Pass keep_consequence = TRUE (Figure_2i.R's
# truncating/non-truncating split) to instead keep every per-consequence
# row (Missense/Stop gained/Splicing/Deletion/their combination/All) with
# its own `Consequence` column, and do that filtering yourself.
load_biobank_or_table <- function(path, keep_consequence = FALSE) {
  grouping_to_classifier <- c(
    'Functional class' = 'StandardizedClass'
    # Every other `Grouping/Calibration` value (ExCALIBR, Gene-specific,
    # Genome-wide aggregation, Domain aggregation, ExCALIBR + REVEL
    # single-gene) already matches the original `Classifier` vocabulary.
  )
  range_to_classification <- c(
    'Functionally abnormal' = 'ABNORMAL',
    'Functionally normal' = 'NORMAL'
    # Every other `Group/Range` value (the ExCALIBR/points/predictor-score
    # bins, e.g. "≤ -1", "≥ +1") already matches the original
    # `Classification` vocabulary.
  )
  dataset_rename <- c(
    'Combined points' = 'Total points'
  )

  if (!file.exists(path)) {
    stop(
      "Biobank odds-ratio table not found at ", path, ". It isn't committed: ",
      "download IGVFFI5542XRSO.tsv.gz from ",
      "https://data.igvf.org/tabular-files/IGVFFI5542XRSO/ into ",
      "data/input/biobank/, or take biobank__IGVFFI5542XRSO.tsv.gz from the ",
      "Zenodo data-prerequisites archive (https://doi.org/10.5281/zenodo.18637473) ",
      "and save it as data/input/biobank/IGVFFI5542XRSO.tsv.gz ",
      "(see docs/biobank_analysis.md).",
      call. = FALSE
    )
  }
  df <- readr::read_tsv(path, show_col_types = FALSE)
  if (!keep_consequence) {
    df <- df %>% dplyr::filter(Consequence == 'All')
  }
  df %>%
    dplyr::transmute(
      Dataset = rename_vocab(`Dataset/Predictor`, dataset_rename),
      Gene = Gene,
      Classifier = rename_vocab(`Grouping/Calibration`, grouping_to_classifier),
      Classification = rename_vocab(`Group/Range`, range_to_classification),
      Consequence = if (keep_consequence) Consequence else NULL,
      LogOR = LogOR,
      LogOR_LI = LogOR_LI,
      LogOR_UI = LogOR_UI,
      `p-value (Holm adjusted)` = `p-value (Holm adjusted)`,
      # `Carrier cases` is privacy-censored to the string "<= 20" whenever
      # the true count is 1-20 (real zeros are left as "0.0", unambiguous and
      # not privacy-sensitive). Every script that reads this table only
      # ever uses `Cases with variants` for a `> 0` presence filter, never
      # the actual count -- so collapsing it to a 0/1 indicator on whether
      # the count is exactly zero preserves that filter exactly without
      # fabricating a fake number for the censored rows. Compared
      # numerically, not as a string: IGVFFI5542XRSO writes counts as
      # decimals ("0.0"), while the earlier All of Us export wrote
      # integers ("0"). "<= 20" parses to NA here and falls through to 1;
      # a blank count (an empty bin with no estimate) stays NA.
      `Cases with variants` = dplyr::case_when(
        is.na(`Carrier cases`) ~ NA_integer_,
        suppressWarnings(as.numeric(`Carrier cases`)) == 0 ~ 0L,
        TRUE ~ 1L
      ),
      # Parsed approximate counts (censored -> 20) for descriptive sample-
      # size annotations only -- see parse_censored_count() above.
      `Carrier cases censored` = is_censored_count(`Carrier cases`),
      `Carrier controls censored` = is_censored_count(`Carrier controls`),
      `Carrier cases` = parse_censored_count(`Carrier cases`),
      `Carrier controls` = parse_censored_count(`Carrier controls`),
      # Total cohort size for this Dataset's cases/controls -- constant
      # across every row of a given Dataset (every Classifier/Classification/
      # Consequence combination), unlike `Carrier cases`/`Carrier controls`
      # above (which vary by row and are privacy-censored). Never censored
      # in IGVFFI5542XRSO (checked all 3,261 rows; blank only for the
      # empty bins), so a plain integer parse is enough -- no
      # parse_censored_count()/is_censored_count().
      `Total cases` = as.integer(`Total cases`),
      `Total controls` = as.integer(`Total controls`)
    )
}
