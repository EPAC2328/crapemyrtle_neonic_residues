
# =============================================================================
# Neonicotinoid residues in crapemyrtle pollen and leaves
# Figure 1: single four-panel figure
#   A  pollen, Year 1      B  pollen, Year 2
#   C  leaves, Year 1      D  leaves, Year 2
#
# Y axes fit each panel's own data: 0 to the next round value above the observed
# maximum. Zoom is applied with coord_cartesian(), never scale_y_continuous(
# limits = ), because the latter deletes out-of-range rows before stat_boxplot
# runs and recomputes the boxes from truncated data.

# Further graph edits were made using Inkscape open access graphical editor.
# =============================================================================

library(dplyr)
library(ggplot2)
library(patchwork)
library(grid)

base_cols <- c("Dinotefuran" = "#E69F00", "Imidacloprid" = "#0072B2")

timing_labels_pollen <- c(postbloom_predormancy = "Fall",
                          prebudbreak_prebloom  = "Winter",
                          postbudbreak_prebloom = "Spring")
timing_labels_leaf   <- c(postbloom_predormancy = "Fall",
                          prebudbreak           = "Winter",
                          postbudbreak_prebloom = "Spring")

BASE_SIZE     <- 14
SHOW_OUTLIERS <- FALSE   # TRUE re-draws points beyond 1.5 x IQR 

# ---- Read data and format -------------------------------------------------------

polResidue  <- read.csv("data_raw/Pollen_res.csv")
leafResidue <- read.csv("data_raw/Leaf_res.csv")

prep <- function(df, timing_map) {
  df %>%
    mutate(
      concentration = ifelse(is.na(concentration), 0, concentration),
      year      = factor(year, levels = sort(unique(year)),
                         labels = c("Year 1", "Year 2")),
      
      timing    = factor(timing, levels = names(timing_map)),
      treatment = factor(treatment, levels = c("Dinotefuran", "Imidacloprid"))
    )
}

polResidue  <- prep(polResidue,  timing_labels_pollen)
leafResidue <- prep(leafResidue, timing_labels_leaf)

# ---- Axis fitting -----------------------------------------------------------

# Next round value above the maximum, in half-order-of-magnitude steps:
# 1,205 -> 1,500;  145 -> 150;  1,878 -> 2,000;  66,000 -> 70,000
nice_max <- function(x) {
  if (!is.finite(x) || x <= 0) return(1)
  mag <- 10^floor(log10(x))
  ceiling(x / (mag / 2)) * (mag / 2)
}

# Upper limit of the drawn data. When outliers are hidden, the tallest data on
# the panel is the top whisker (maximum value within 1.5 x IQR), 
# not the maximum observation — fitting to the maximum leaves a large empty band above the boxes.
drawn_max <- function(d) {
  if (SHOW_OUTLIERS) return(max(d$concentration, na.rm = TRUE))
  d %>%
    group_by(timing, treatment) %>%
    summarise(w = suppressWarnings(
      grDevices::boxplot.stats(concentration)$stats[5]),
      .groups = "drop") %>%
    pull(w) %>%
    max(na.rm = TRUE)
}

# ---- Panel builder ----------------------------------------------------------

make_panel <- function(df, year_lab, tag, y_lab = NULL,
                       show_x = FALSE, show_year = FALSE, ylim_upper = NULL,
                       y_breaks = waiver(),
                       tag_pos = c(0.005, 0.995), left_margin = 4,
                       x_labels = waiver(), drop_x = FALSE) {
  
  d <- filter(df, year == year_lab)
  if (is.null(ylim_upper)) ylim_upper <- nice_max(drawn_max(d))
  
  p <- ggplot(d, aes(x = timing, y = concentration, fill = treatment)) +
    geom_boxplot(position = position_dodge(width = 0.8), width = 0.65,
                 colour = "black", linewidth = 0.6, fatten = 2.2,
                 outlier.shape = if (SHOW_OUTLIERS) 21 else NA,
                 outlier.size = 1.9, outlier.fill = "white")
  
  if (show_year) {
    p <- p + annotate("text", x = 0.55, y = ylim_upper * 0.94, label = year_lab,
                      size = BASE_SIZE / 2.6, hjust = 0, fontface = "bold")
  }
  
  p +
    scale_x_discrete(drop = drop_x, labels = x_labels) +
    scale_y_continuous(breaks = y_breaks,
                       expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = c(0, ylim_upper)) +   # zooms, does NOT delete rows
    scale_fill_manual(values = base_cols, name = NULL) +
    labs(x = NULL, y = y_lab, tag = tag) +
    theme_classic(base_size = BASE_SIZE) +
    theme(
      axis.line         = element_line(linewidth = 0.7, colour = "black"),
      axis.ticks        = element_line(linewidth = 0.7, colour = "black"),
      axis.ticks.length = unit(0.2, "cm"),
      axis.text         = element_text(colour = "black"),
      axis.text.x       = if (show_x) element_text(size = BASE_SIZE * 0.9)
      else element_blank(),
      axis.title.y      = element_text(size = BASE_SIZE * 0.9,
                                       margin = margin(r = 6)),
      # hjust/vjust anchor the tag by its top-left corner rather than its centre
      # (the default), so a position near 1 sits inside the top margin band
      # instead of being half-clipped or dropping onto the tick labels
      plot.tag          = element_text(size = BASE_SIZE, face = "bold",
                                       hjust = 0, vjust = 1),
      plot.tag.position = tag_pos,
      plot.margin       = margin(22, 10, 8, left_margin)
    )
}

# ---- Assemble ---------------------------------------------------------------

# Year label appears once per column, in the top row. To put it on A and C
# instead (once per row), move show_year = TRUE from pB to pC.
pA <- make_panel(polResidue,  "Year 1", tag = "A", show_year = TRUE,
                 show_x = TRUE, y_lab = "Pollen residue (ng/g)",
                 x_labels = timing_labels_pollen)
pB <- make_panel(polResidue,  "Year 2", tag = "B", show_year = TRUE,
                 show_x = TRUE, x_labels = timing_labels_pollen)
# drop_x = TRUE removes the empty spring level: no leaves were sampled in the
# first flush from spring-treated trees, since those trees had not yet been
# treated when the first-flush samples were taken
pC <- make_panel(leafResidue, "Year 1", tag = "C", show_x = TRUE,
                 y_lab = "Leaf residue (ng/g)",
                 ylim_upper = 100, y_breaks = seq(0, 100, by = 25),
                 x_labels = timing_labels_leaf, drop_x = TRUE)
pD <- make_panel(leafResidue, "Year 2", tag = "D", show_x = TRUE,
                 y_breaks = seq(0, 30000, by = 10000),
                 x_labels = timing_labels_leaf)

res_panel <- ((pA | pB) / (pC | pD)) +
  plot_layout(guides = "collect") +
  plot_annotation(
    # x-axis title for the whole figure. Using a caption rather than a separate
    # patchwork row means the layout reserves space for it, so it cannot be
    # clipped at the bottom edge the way a tiny wrap_elements() row was.
    caption = "Application timing",
    theme = theme(
      plot.caption = element_text(size = BASE_SIZE, hjust = 0.5,
                                  margin = margin(t = 2, b = 2)),
      # outer margins keep the collected legend and the caption off the edges
      plot.margin  = margin(t = 18, r = 12, b = 8, l = 8)
    )
  ) &
  # guides() removes the legend title at the guide level; legend.title =
  # element_blank() removes it at the theme level. Belt and braces: a title slot
  # that survives one of the two is what draws the clipped mark above the keys.
  guides(fill = guide_legend(title = NULL, byrow = TRUE)) &
  theme(legend.position    = "top",
        legend.justification = "right",
        legend.direction   = "horizontal",
        legend.title       = element_blank(),
        legend.text        = element_text(size = BASE_SIZE),
        # keys sized generously so the boxplot key glyph (which draws whiskers
        # above and below the box) is not clipped by the key boundary
        legend.key.size    = unit(1.2, "lines"),
        legend.margin      = margin(t = 4, b = 4),
        legend.box.margin  = margin(t = 4, b = 6),
        legend.box.spacing = unit(6, "pt"))

res_panel


ggsave("Outputs/residue_panel_fixed.pdf", res_panel, device = cairo_pdf, family = "Arial", width = 7, height = 8)




