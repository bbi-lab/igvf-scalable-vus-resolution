# Figure 5 discordance table
#
# Replaces Figure 5's former metrics panels (b-c, e-f) with one table of
# control discordance under different denominators, for ClinVar and ClinGen
# Evidence Repository controls, each over all variants and missense only.
# For every predictor (REVEL, AlphaMissense, MutPred2) the table reports:
#
#   Controls                       PLP + BLB controls evaluated
#   Reverted to VUS                controls our method classifies Uncertain
#   Discordant / all controls      PLP->BLB + BLB->PLP, over all controls
#   Discordant / determinate calls the same, over PLP/BLB calls only
#   PLP -> BLB, BLB -> PLP         the two directions of discordance
#
# Classifications are our method's (ExCALIBR/OddsPath functional evidence +
# the predictor's gene-specific calibration, genome-wide fallback): the
# Class_REVEL/Class_AM/Class_MP2 columns of Supplementary_Data_5.xlsx's
# controls_*_GeneSpecific and ClinGen_Repo_*_GeneSpecific sheets -- the same
# sheets, columns and label sets as Figure5_6.Rmd's confusion matrices and
# src/mave_dataset_stats.py's compute_control_concordance.
#
# The table is drawn with grid at real print size: TABLE_WIDTH_IN wide
# (a 6.5" column), including PAD_MM of padding on every side.
#
# Writes to data/output/figures/assets/figure_5/:
#   discordance_table.pdf  the table (cairo_pdf, Arial)
#   discordance_table.svg  the same, for editing in Illustrator
#   discordance_table.tsv  the underlying counts, for checking
#
# Run from this directory in the r-figures container (see docs/figures.md):
#   docker compose run --rm -w /usr/src/app/notebooks/figures/figure_5_6 \
#     r-figures Figure_5_discordance_table.R

library(dplyr)
library(readxl)
library(grid)
library(extrafont)

loadfonts(device = "all", quiet = TRUE)

DATA_FILE <- "../../../data/output/supplementary_data/Supplementary_Data_5.xlsx"
OUT_DIR <- "../../../data/output/figures/assets/figure_5"

# ---- Layout (print size) ----
TABLE_WIDTH_IN <- 6.5
PAD_MM <- 3
FONT_FAMILY <- "Arial"
BODY_PT <- 7
HEADER_PT <- 7
ROW_HEIGHT_MM <- 4.2
HEADER_HEIGHT_MM <- 8.5
# Extra space between scope groups, on top of the rule that separates them.
GROUP_GAP_MM <- 1.2
CELL_PAD_MM <- 1.5
# grid's lwd is in units of 1/96 inch (0.75 pt), so divide a width in points by 0.75.
RULE_HEAVY_LWD <- 0.75 / 0.75 # 0.75 pt: top and bottom of the table
RULE_LIGHT_LWD <- 0.5 / 0.75 # 0.5 pt: under the header and between scope groups

# Relative column widths, scaled to fill the table's width inside the padding.
COLUMNS <- tibble::tribble(
  ~key,             ~header,                             ~rel, ~align,
  "scope",          "Scope",                              1.10, "left",
  "predictor",      "Predictor",                          1.15, "left",
  "controls",       "Controls",                           0.80, "right",
  "vus",            "Reverted\nto VUS",                   1.10, "right",
  "disc_all",       "Discordant /\nall controls",         1.15, "right",
  "disc_det",       "Discordant /\ndeterminate calls",    1.40, "right",
  "plp_blb",        "PLP → BLB",                          1.00, "right",
  "blb_plp",        "BLB → PLP",                          1.00, "right"
)

# ---- Data ----
PREDICTORS <- tibble::tribble(
  ~predictor,      ~suffix, ~class_col,
  "REVEL",         "REVEL", "Class_REVEL",
  "AlphaMissense", "AM",    "Class_AM",
  "MutPred2",      "MP2",   "Class_MP2"
)
SOURCES <- list(
  ClinVar = list(
    sheet = "controls_%s_GeneSpecific",
    label_col = "clnsig_group_18_25",
    plp = c("Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"),
    blb = c("Benign", "Likely benign", "Benign/Likely benign")
  ),
  ClinGen = list(
    sheet = "ClinGen_Repo_%s_GeneSpecific",
    label_col = "Updated_Classification_ClinGen_repo",
    plp = c("Pathogenic", "Likely Pathogenic"),
    blb = c("Benign", "Likely Benign")
  )
)
CALL_PLP <- c("Pathogenic", "Likely Pathogenic")
CALL_BLB <- c("Benign", "Likely Benign")
SCOPES <- c(all = "All variants", missense = "Missense")

count_discordance <- function(df, source, class_col) {
  label <- df[[source$label_col]]
  call <- df[[class_col]]
  is_plp <- label %in% source$plp
  is_blb <- label %in% source$blb
  call_plp <- call %in% CALL_PLP
  call_blb <- call %in% CALL_BLB
  in_scope <- is_plp | is_blb
  tibble(
    controls = sum(in_scope),
    vus = sum(in_scope & !call_plp & !call_blb),
    plp_blb = sum(is_plp & call_blb),
    blb_plp = sum(is_blb & call_plp)
  )
}

counts <- list()
for (source_name in names(SOURCES)) {
  source <- SOURCES[[source_name]]
  for (i in seq_len(nrow(PREDICTORS))) {
    p <- PREDICTORS[i, ]
    # readxl warns about coercing text to numbers in HGNC_id (column D), which
    # this table doesn't use.
    df <- suppressWarnings(read_excel(DATA_FILE, sheet = sprintf(source$sheet, p$suffix)))
    for (scope in names(SCOPES)) {
      scoped <- if (scope == "missense") df[df$simplified_consequence %in% "missense_variant", ] else df
      counts[[length(counts) + 1]] <- count_discordance(scoped, source, p$class_col) %>%
        mutate(source = source_name, scope = SCOPES[[scope]], predictor = p$predictor, .before = 1)
    }
  }
}
counts <- bind_rows(counts) %>%
  mutate(
    determinate = controls - vus,
    discordant = plp_blb + blb_plp,
    source = factor(source, names(SOURCES)),
    scope = factor(scope, SCOPES),
    predictor = factor(predictor, PREDICTORS$predictor)
  ) %>%
  arrange(source, scope, predictor)

# ---- Formatting ----
fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")
# One decimal place, or two below 1% so small rates (e.g. 0.75%) keep a
# significant digit.
fmt_pct <- function(k, n) {
  p <- 100 * k / n
  ifelse(n == 0, "–", ifelse(p < 1 & p > 0, sprintf("%.2f%%", p), sprintf("%.1f%%", p)))
}

display <- counts %>%
  mutate(
    scope_label = paste0(source, "\n", ifelse(scope == "Missense", "missense", "all variants")),
    controls_txt = fmt_n(controls),
    vus_txt = sprintf("%s (%s)", fmt_n(vus), fmt_pct(vus, controls)),
    disc_all_txt = sprintf("%s (%s)", fmt_n(discordant), fmt_pct(discordant, controls)),
    disc_det_txt = sprintf("%s/%s (%s)", fmt_n(discordant), fmt_n(determinate), fmt_pct(discordant, determinate)),
    plp_blb_txt = fmt_n(plp_blb),
    blb_plp_txt = fmt_n(blb_plp)
  )

# ---- Drawing ----
table_width_mm <- TABLE_WIDTH_IN * 25.4
inner_width_mm <- table_width_mm - 2 * PAD_MM
col_widths <- COLUMNS$rel / sum(COLUMNS$rel) * inner_width_mm
col_left <- PAD_MM + c(0, cumsum(col_widths)[-length(col_widths)])

groups <- display %>% distinct(source, scope, scope_label)
n_groups <- nrow(groups)
rows_per_group <- nrow(PREDICTORS)
body_height_mm <- n_groups * rows_per_group * ROW_HEIGHT_MM + (n_groups - 1) * GROUP_GAP_MM
total_height_mm <- 2 * PAD_MM + HEADER_HEIGHT_MM + body_height_mm

body_gp <- gpar(fontfamily = FONT_FAMILY, fontsize = BODY_PT, lineheight = 1.0)
header_gp <- gpar(fontfamily = FONT_FAMILY, fontsize = HEADER_PT, fontface = "bold", lineheight = 1.0)

# y in mm measured down from the top edge.
y_mm <- function(from_top) unit(total_height_mm - from_top, "mm")

cell_text <- function(label, col, y_center_mm, gp) {
  align <- COLUMNS$align[col]
  x <- if (align == "left") col_left[col] + CELL_PAD_MM else col_left[col] + col_widths[col] - CELL_PAD_MM
  textGrob(label, x = unit(x, "mm"), y = y_mm(y_center_mm), hjust = if (align == "left") 0 else 1,
           vjust = 0.5, gp = gp)
}
rule <- function(from_top, lwd) {
  segmentsGrob(x0 = unit(PAD_MM, "mm"), x1 = unit(PAD_MM + inner_width_mm, "mm"),
               y0 = y_mm(from_top), y1 = y_mm(from_top), gp = gpar(lwd = lwd, col = "black", lineend = "butt"))
}

grobs <- list()
top_mm <- PAD_MM
grobs <- c(grobs, list(rule(top_mm, RULE_HEAVY_LWD)))
for (j in seq_len(nrow(COLUMNS))) {
  grobs <- c(grobs, list(cell_text(COLUMNS$header[j], j, top_mm + HEADER_HEIGHT_MM / 2, header_gp)))
}
cursor <- top_mm + HEADER_HEIGHT_MM
grobs <- c(grobs, list(rule(cursor, RULE_LIGHT_LWD)))

value_cols <- c(predictor = "predictor", controls = "controls_txt", vus = "vus_txt", disc_all = "disc_all_txt",
                disc_det = "disc_det_txt", plp_blb = "plp_blb_txt", blb_plp = "blb_plp_txt")
for (g in seq_len(n_groups)) {
  if (g > 1) {
    cursor <- cursor + GROUP_GAP_MM / 2
    grobs <- c(grobs, list(rule(cursor, RULE_LIGHT_LWD)))
    cursor <- cursor + GROUP_GAP_MM / 2
  }
  rows <- display %>% filter(source == groups$source[g], scope == groups$scope[g])
  group_top <- cursor
  for (r in seq_len(nrow(rows))) {
    y_center <- cursor + ROW_HEIGHT_MM / 2
    for (key in names(value_cols)) {
      j <- match(key, COLUMNS$key)
      grobs <- c(grobs, list(cell_text(as.character(rows[[value_cols[[key]]]][r]), j, y_center, body_gp)))
    }
    cursor <- cursor + ROW_HEIGHT_MM
  }
  grobs <- c(grobs, list(cell_text(groups$scope_label[g], 1, (group_top + cursor) / 2, body_gp)))
}
grobs <- c(grobs, list(rule(cursor, RULE_HEAVY_LWD)))

table_grob <- do.call(grobTree, grobs)

# ---- Output ----
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
width_in <- table_width_mm / 25.4
height_in <- total_height_mm / 25.4

cairo_pdf(file.path(OUT_DIR, "discordance_table.pdf"), width = width_in, height = height_in, family = FONT_FAMILY)
grid.draw(table_grob)
invisible(dev.off())

svglite::svglite(file.path(OUT_DIR, "discordance_table.svg"), width = width_in, height = height_in)
grid.draw(table_grob)
invisible(dev.off())

counts %>%
  select(source, scope, predictor, controls, vus, determinate, discordant, plp_blb, blb_plp) %>%
  readr::write_tsv(file.path(OUT_DIR, "discordance_table.tsv"))

message(sprintf("Wrote discordance_table.{pdf,svg,tsv} to %s (%.1f x %.1f mm)", OUT_DIR, table_width_mm,
                total_height_mm))
