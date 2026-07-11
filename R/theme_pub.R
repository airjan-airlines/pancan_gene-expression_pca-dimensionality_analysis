# =============================================================================
# theme_pub.R  —  Unified publication figure styling (sourced by 00_setup.R)
#
# A clean, journal-standard aesthetic: minimal frame, real axis lines, no
# chartjunk gridlines, consistent type sizes, and colorblind-safe palettes.
# Continuous scales use viridis (built into ggplot2 — no extra packages).
# =============================================================================

# Figure font: prefer a clean sans-serif (scientific-figure convention);
# fall back gracefully if unavailable.
FONT_FIG <- tryCatch({
  fams <- systemfonts::system_fonts()$family
  pick <- c("Helvetica", "Arial", "Helvetica Neue")
  hit  <- pick[pick %in% fams]
  if (length(hit)) hit[1] else "sans"
}, error = function(e) "sans")

# ---- Theme -------------------------------------------------------------------
theme_pub <- function(base_size = 9) {
  half <- base_size * 0.9
  theme_classic(base_size = base_size, base_family = FONT_FIG) +
    theme(
      plot.title      = element_text(size = base_size + 1, face = "bold", hjust = 0),
      plot.subtitle   = element_text(size = half, color = "grey30"),
      axis.title      = element_text(size = base_size),
      axis.text       = element_text(size = half, color = "black"),
      axis.line       = element_line(linewidth = 0.4, color = "black"),
      axis.ticks      = element_line(linewidth = 0.4, color = "black"),
      legend.title    = element_text(size = half),
      legend.text     = element_text(size = half),
      legend.key.size = unit(0.9, "lines"),
      plot.tag        = element_text(size = base_size + 2, face = "bold"),
      strip.background = element_blank(),
      strip.text      = element_text(size = base_size, face = "bold"),
      plot.margin     = margin(6, 6, 6, 6)
    )
}

# ---- Colorblind-safe categorical palette for the 12 cancer types -------------
# Curated for maximal separability under common CVD types.
PAL_CANCER <- c(
  BLCA = "#1f78b4", BRCA = "#e31a1c", COAD = "#33a02c", GBM  = "#ff7f00",
  HNSC = "#6a3d9a", KIRC = "#b15928", LAML = "#a6cee3", LUAD = "#fb9a99",
  LUSC = "#b2df8a", OV   = "#fdbf6f", READ = "#cab2d6", UCEC = "#f781bf"
)
scale_color_cancer <- function(...) scale_color_manual(values = PAL_CANCER, name = "Cancer type", ...)
scale_fill_cancer  <- function(...) scale_fill_manual(values = PAL_CANCER,  name = "Cancer type", ...)

# ---- Continuous SCNA-burden scale (viridis, colorblind-safe) -----------------
scale_color_burden <- function(name = "Weighted\nSCNA burden", ...)
  scale_color_viridis_c(option = "viridis", direction = 1, name = name, ...)
scale_fill_burden  <- function(name = "Weighted\nSCNA burden", ...)
  scale_fill_viridis_c(option = "viridis", direction = 1, name = name, ...)

# Two-level low/high accent (colorblind-safe blue/orange)
PAL_LOWHIGH <- c(Low = "#0072B2", High = "#D55E00")
