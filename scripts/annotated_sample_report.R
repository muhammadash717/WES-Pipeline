#!/usr/bin/env Rscript
# =============================================================================
#  Variant Annotation Report Generator
#  Usage:  Rscript variant_report.R <input.tsv>
#  Output: <input>.pdf  (same directory as input)
# =============================================================================

# ── 1. Setup & Dependencies ──────────────────────────────────────────────────
required_pkgs <- c("ggplot2", "dplyr", "tidyr", "gridExtra", "grid", "scales")
missing_pkgs  <- required_pkgs[!sapply(required_pkgs, requireNamespace, quietly = TRUE)]

if (length(missing_pkgs) > 0) {
  message("Installing missing packages: ", paste(missing_pkgs, collapse = ", "))
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org", quiet = TRUE)}

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(scales)
  library(gridExtra); library(tidyr); library(grid)})

# ── 2. Constants & Styles ────────────────────────────────────────────────────
C_BG      <- "#FFFFFF"
C_PANEL   <- "#F8FAFC"
C_GRID    <- "#E2E8F0"
C_BORDER  <- "#CBD5E1"
C_T1      <- "#0F172A"
C_T2      <- "#475569"
C_T3      <- "#94A3B8"
C_ACCENT  <- "#2563EB"
C_HDR_BG  <- "#1E3A5F"
C_HDR_FG  <- "#FFFFFF"
C_ROW_A   <- "#FFFFFF"
C_ROW_B   <- "#F1F5F9"
C_DIV     <- "#E2E8F0"

# ── 3. Helper Functions ──────────────────────────────────────────────────────

base_theme <- function(base_size = 11) {
  theme_minimal(base_size = base_size) %+replace% theme(
    plot.background   = element_rect(fill = C_BG,    colour = NA),
    panel.background  = element_rect(fill = C_PANEL, colour = NA),
    panel.grid.major  = element_line(colour = C_GRID, linewidth = 0.4),
    panel.grid.minor  = element_blank(),
    axis.line         = element_line(colour = C_BORDER, linewidth = 0.4),
    axis.text         = element_text(colour = C_T2, size = base_size * 0.82),
    axis.title        = element_text(colour = C_T1, size = base_size * 0.9),
    plot.title        = element_text(colour = C_T1, face = "bold", size = base_size * 1.05, hjust = 0),
    plot.subtitle     = element_text(colour = C_T2, size = base_size * 0.85, hjust = 0),
    plot.margin       = margin(10, 14, 10, 14))}

page_header <- function(title) {
  title_g <- textGrob(title, x = 0, hjust = 0, gp = gpar(col = C_T1, fontface = "bold", fontsize = 15))
  rule_g  <- linesGrob(x = c(0, 1), y = c(0, 0), gp = gpar(col = C_ACCENT, lwd = 2))
  arrangeGrob(title_g, rule_g, heights = unit(c(0.52, 0.10), "cm"), ncol = 1)}

light_table <- function(df_tab, fontsize = 9.5) {
  nr <- nrow(df_tab)
  nc <- ncol(df_tab)
  tt <- ttheme_minimal(
    core = list(fg_params = list(col = C_T1, fontsize = fontsize, hjust = 0.5, x = 0.5),
                bg_params = list(fill = rep(c(C_ROW_A, C_ROW_B), length.out = nr), col  = C_GRID)),
    colhead = list(fg_params = list(col = C_HDR_FG, fontface = "bold", fontsize = fontsize + 0.5, hjust = 0.5, x = 0.5),
                   bg_params = list(fill = C_HDR_BG, col = C_HDR_BG)))
  tableGrob(df_tab, rows = NULL, theme = tt)}

draw_page <- function(grob, page_num) {
  grid.newpage()
  grid.rect(gp = gpar(fill = C_BG, col = NA))
  pushViewport(viewport(x = 0.5, y = 0.5, width = 0.94, height = 0.94))
  grid.draw(grob)
  popViewport()
  grid.text(paste("Page", page_num), x = 0.97, y = 0.018, just = c("right","bottom"), gp = gpar(col = C_T3, fontsize = 7.5))}

# ── 4. CLI Arguments & Data Loading ──────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) stop("Usage: Rscript variant_report.R <input.tsv>")

input_file  <- args[1]
if (!file.exists(input_file)) stop("File not found: ", input_file)

sample_name <- tools::file_path_sans_ext(basename(input_file))
output_pdf  <- file.path(dirname(input_file), paste0(sample_name, ".pdf"))

df <- read.delim(input_file, sep = "\t", stringsAsFactors = FALSE, na.strings = c("", "NA", "N/A", "."))

# ── 5. Data Processing ───────────────────────────────────────────────────────
ps      <- suppressWarnings(as.numeric(df$priority_score))
ps_min  <- round(min(ps, na.rm = TRUE), 1)
ps_max  <- round(max(ps, na.rm = TRUE), 1)
n_total <- nrow(df)

# Summary table data
summary_tbl <- data.frame(
  Metric = c("Total Variants", "Unique Genes", "Chromosomes", "Heterozygous", "Homozygous", "PS Range"),
  Value  = c(n_total,
    length(unique(na.omit(df$franklin_gene))),
    length(unique(na.omit(df$chr))),
    sum(df$zygosity == "heterozygous", na.rm = TRUE),
    sum(df$zygosity == "homozygous",   na.rm = TRUE),
    paste0(ps_min, " \u2013 ", ps_max)))

# Score Distribution table
ps_tbl <- data.frame(
  `Score Range` = c("> 40", "20 \u2013 40", "10 \u2013 20", "0 \u2013 10", "< 0"),
  Count = c(
    sum(ps > 40, na.rm = TRUE),
    sum(ps > 20 & ps <= 40, na.rm = TRUE),
    sum(ps > 10 & ps <= 20, na.rm = TRUE),
    sum(ps >= 0 & ps <= 10, na.rm = TRUE),
    sum(ps < 0, na.rm = TRUE)),check.names = FALSE)

# Top Priority Variants table
top_variants <- df %>% filter(!is.na(priority_score)) %>%
  arrange(desc(priority_score)) %>% head(10) %>%
  select(Gene = franklin_gene, Variant = franklin_c_dot,
    Zygosity = zygosity, Franklin = franklin_classification,
    GeneBe = genebe_acmg_classification, OMIM = OMIM) %>%
  mutate(OMIM = gsub(" \\| ", "\n", OMIM), Zygosity = gsub("zygous", "", Zygosity))

# ── 6. Visualization ─────────────────────────────────────────────────────────
p_hist <- ggplot(data.frame(ps = ps[!is.na(ps)]), aes(x = ps)) +
  geom_histogram(aes(fill = after_stat(x)), bins = 28, colour = "white", linewidth = 0.2) +
  scale_fill_gradient2(low = C_ACCENT, mid = "#8B5CF6", high = "#DC2626", midpoint = 0, guide = "none") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = C_T2, linewidth = 0.7) +
  labs(title = "Priority Score Distribution",
       subtitle = sprintf("Median %.1f | Mean %.1f", median(ps, na.rm=TRUE), mean(ps, na.rm=TRUE)),
       x = "Priority Score", y = "Count") +
  base_theme() + 
  theme(panel.grid.major.x = element_blank())

# ── 7. PDF Rendering ─────────────────────────────────────────────────────────
cat("Generating report:", output_pdf, "\n")
cairo_pdf(output_pdf, width = 11.7, height = 8.27, onefile = TRUE)

# PAGE 1: Cover Page
grid.newpage()
grid.rect(gp = gpar(fill = C_BG, col = NA))
grid.rect(x = 0, y = 0, width = 0.007, height = 1, just = c("left","bottom"), gp = gpar(fill = C_ACCENT, col = NA))
grid.text("VARIANT ANNOTATION REPORT", x = 0.06, y = 0.70, just = c("left","bottom"), gp = gpar(col = C_T1, fontsize = 30, fontface = "bold"))
grid.text(sample_name, x = 0.06, y = 0.61, just = c("left","bottom"), gp = gpar(col = C_ACCENT, fontsize = 18))
grid.lines(x = c(0.06, 0.94), y = c(0.585, 0.585), gp = gpar(col = C_DIV, lwd = 1.5))
grid.text(paste("Generated:", format(Sys.Date(), "%B %d, %Y")), x = 0.06, y = 0.31, just = c("left","bottom"), gp = gpar(col = C_T3, fontsize = 9.5))

# PAGE 2: Summary & Histogram
hdr2  <- page_header("Summary Overview")
left  <- arrangeGrob(
  textGrob("Sample Statistics", x=0, hjust=0, gp=gpar(col=C_T1, fontface="bold")),
  light_table(summary_tbl),
  textGrob("Priority Score Tiers", x=0, hjust=0, gp=gpar(col=C_T1, fontface="bold")),
  light_table(ps_tbl),
  heights = unit(c(1, 4.5, 1, 4), "cm"), ncol = 1)

body2 <- arrangeGrob(left, ggplotGrob(p_hist), ncol = 2, widths = c(1, 1.6))
draw_page(arrangeGrob(hdr2, body2, heights = unit(c(0.75, 12), "cm"), ncol = 1), 2)

# PAGE 3: Top Priority Variants
hdr3  <- page_header("Top Priority Variants")
body3 <- arrangeGrob(light_table(top_variants), ncol = 1)
draw_page(arrangeGrob(hdr3, body3, heights = unit(c(1, 15), "cm"), ncol = 1), 3)

dev.off()
cat("Done!\n")