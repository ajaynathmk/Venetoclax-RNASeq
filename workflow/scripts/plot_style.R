# Shared figure style, sourced by 07_deseq2.R and 08_enrichment.R.
# Boxed panel, light grid, bold title + grey subtitle, legend at the bottom,
# text sizes within journal limits (5-8 pt), Okabe-Ito colour-blind-safe palette.

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(grid)
})

pal_cell <- c(MHHCALL4 = "#0072B2", MUTZ5 = "#D55E00", TVA1 = "#009E73")
pal_trt  <- c(DMSO = "#E69F00", Venetoclax = "#CC79A7")
col_up   <- "#D55E00"

base_family <- "Arial"          # falls back to Liberation Sans/Helvetica if missing
pt_to_mm    <- 1 / ggplot2::.pt # ggplot text "size" is in mm

theme_pub <- function(base_size = 7) {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(panel.border     = element_rect(colour = "grey20", fill = NA, linewidth = 0.4),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
          panel.grid.minor = element_blank(),
          axis.text        = element_text(colour = "grey25", size = 6),
          axis.title       = element_text(size = 7),
          axis.ticks       = element_line(colour = "grey20", linewidth = 0.3),
          plot.title       = element_text(size = 8, face = "bold"),
          plot.subtitle    = element_text(size = 6, colour = "grey30"),
          plot.title.position = "plot",
          plot.tag         = element_text(size = 8, face = "bold"),
          legend.position  = "bottom",
          legend.text      = element_text(size = 6),
          legend.title     = element_text(size = 7),
          legend.key       = element_blank(),
          legend.key.size  = unit(3, "mm"),
          plot.margin      = margin(4, 4, 4, 4))
}

# power-of-ten axis labels instead of 1e+03
lab_pow10 <- scales::trans_format("log10", scales::math_format(10^.x))

# vector PDF (embedded fonts) + 300 dpi PNG preview; sizes in mm
# (single column 89 mm, double column 183 mm)
save_fig <- function(plot, name, width_mm, height_mm, dir) {
  w <- width_mm / 25.4; h <- height_mm / 25.4
  ggsave(file.path(dir, paste0(name, ".pdf")), plot,
         width = w, height = h, device = cairo_pdf)
  ggsave(file.path(dir, paste0(name, ".png")), plot,
         width = w, height = h, dpi = 300)
}

save_grid <- function(gt, name, width_mm, height_mm, dir) {
  w <- width_mm / 25.4; h <- height_mm / 25.4
  cairo_pdf(file.path(dir, paste0(name, ".pdf")), width = w, height = h)
  grid.draw(gt); invisible(dev.off())
  png(file.path(dir, paste0(name, ".png")),
      width = w, height = h, units = "in", res = 300)
  grid.draw(gt); invisible(dev.off())
}

# directory of the running script (for sourcing siblings), also works interactively
script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else "workflow/scripts"
}
