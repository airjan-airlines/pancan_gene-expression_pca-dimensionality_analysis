# =============================================================================
# 00_setup.R  —  Shared setup: libraries, paths, seeding, fonts, helpers
# Sourced by every stage script. Does NOT load data or run analyses.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

# ---- Paths -------------------------------------------------------------------
# All paths are relative to the project root (run scripts from the root).
PATHS <- list(
  expr      = "PanCan12.3602-corrected-v3.txt",
  scna      = "all_lesions.conf_95.pancan12.txt",
  cache     = "results",            # cached .rds intermediates
  ext       = "data_external",      # downloaded auxiliary data
  fig       = "outputs/figures",
  tab       = "outputs/tables"
)
for (d in c(PATHS$cache, PATHS$ext, PATHS$fig, PATHS$tab)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# ---- Reproducibility ---------------------------------------------------------
# Global default seed. NOTE: every stochastic step re-seeds locally (see
# helper `with_seed`) so results do not depend on execution order — this fixes
# the original single-set.seed(42)-at-top fragility.
GLOBAL_SEED <- 42
set.seed(GLOBAL_SEED)

# Run an expression under a fixed, restored RNG state.
with_seed <- function(seed, expr) {
  if (exists(".Random.seed", envir = .GlobalEnv)) {
    old <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(assign(".Random.seed", old, envir = .GlobalEnv))
  }
  set.seed(seed)
  force(expr)
}

# ---- Fonts (non-blocking) ----------------------------------------------------
# The original code called extrafont::font_import(), which scans the whole
# system for fonts and can take minutes or hang in a headless session. We avoid
# it entirely: use "Times New Roman" only if the OS already exposes it to the
# graphics device, otherwise fall back to the generic "serif" family (which
# renders as a Times-like serif on macOS). Visually equivalent for the paper.
PLOT_FONT <- tryCatch({
  fams <- systemfonts::system_fonts()$family
  if ("Times New Roman" %in% fams) "Times New Roman" else "serif"
}, error = function(e) "serif")

# Publication figure styling: unified theme + colorblind-safe palettes.
if (file.exists("R/theme_pub.R")) source("R/theme_pub.R")

# Backward-compatible alias for earlier scripts that call theme_paper().
theme_paper <- function(base_size = 9) theme_pub(base_size)

# ---- Small helpers -----------------------------------------------------------
# Standardise a TCGA barcode to the 16-char sample-level id (TCGA-XX-XXXX-01A).
tcga16 <- function(x) substr(sub(".*(TCGA[^\\s]*)", "\\1", x), 1, 16)

# Cache wrapper: compute once, reuse the .rds on subsequent runs.
cached <- function(name, expr, force = FALSE) {
  f <- file.path(PATHS$cache, paste0(name, ".rds"))
  if (file.exists(f) && !force) {
    message("  [cache] loading ", name)
    return(readRDS(f))
  }
  message("  [cache] computing ", name, " (this one is heavy the first time)")
  val <- force(expr)
  saveRDS(val, f)
  val
}

message("setup complete | font = ", PLOT_FONT, " | seed = ", GLOBAL_SEED)
