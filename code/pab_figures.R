# Figure settings following the Paleobiology Electronic Figure Guidelines
# (1 col = 9 cm, 2 col = 18 cm, max height 24 cm, sans serif >= 8 pt,
# lines >= 0.3 pt, vector PDF with embedded fonts, names Fig<N>_<1|2>col.pdf)
library(ggplot2)

pab_width = c(`1` = 9, `2` = 18)   # cm
pab_max_h = 24                      # cm
pab_dpi   = c(line = 1200, halftone = 600, combination = 800)
lw = function(pt) pt / 2.13         # pt -> ggplot linewidth
fs = function(pt) pt / .pt          # pt -> geom_text size
lw_main = lw(1.5)                   # data lines, clearly thicker than correlation lines
lw_corr = 0.3                       # correlation / reference lines (~0.64 pt)

theme_pab = function(base_size = 8, base_family = "Arial") {
  theme_classic(base_size = base_size, base_family = base_family,
                base_line_size = lw(0.5), base_rect_size = lw(0.5)) +
    theme(
      axis.text   = element_text(size = base_size, colour = "black"),
      legend.text = element_text(size = base_size),
      strip.text  = element_text(size = base_size),
      strip.background = element_blank(),
      plot.title  = element_text(size = base_size + 1),
      plot.tag    = element_text(size = base_size + 2, face = "bold"),
      plot.tag.position = "topleft"
    )
}

# colour-blind safe defaults (no red/green, blue/yellow contrasts carrying meaning)
# viridis for ordered factors (distance from shore, sampling rate), cut before
# the bright yellow end so it stays visible on light grey backgrounds
pab_discrete_colour = function(...) scale_colour_viridis_d(end = 0.85, ...)
pab_discrete_fill   = function(...) scale_fill_viridis_d(end = 0.85, ...)
okabe_ito = unname(palette.colors(palette = "Okabe-Ito"))[-1] # drop black

# panel labels for ggpubr::ggarrange: bold, 10 pt, sans serif, upper left
pab_label_font = list(size = 10, face = "bold", family = "Arial")

# fig: figure number; cols: 1 or 2; height in cm
# type: "vector" (PDF) or raster type "line" / "halftone" / "combination" (TIFF)
pab_save = function(plot, fig, cols = 1, height, type = "vector",
                    dir = "figs/ms", png_dpi = 600) {
  # build the plot before the device opens: lazily evaluated ggpubr calls
  # (e.g. get_legend) otherwise draw a blank first page into the PDF
  force(plot)
  stopifnot(cols %in% c(1, 2), height <= pab_max_h)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  w = pab_width[[as.character(cols)]]
  stem = file.path(dir, sprintf("Fig%s_%dcol", fig, cols))
  if (type == "vector") {
    ggsave(paste0(stem, ".pdf"), plot, width = w, height = height,
           units = "cm", device = cairo_pdf, bg = "white") # cairo_pdf embeds fonts
    # raster copy for review / previews. 600 dpi keeps the largest figure
    # (18 x 24 cm) at ~24 MP, below the 40 MP limit for review submissions
    ggsave(paste0(stem, ".png"), plot, width = w, height = height,
           units = "cm", dpi = png_dpi, device = "png", type = "cairo",
           bg = "white")
  } else {
    ggsave(paste0(stem, ".tif"), plot, width = w, height = height,
           units = "cm", dpi = pab_dpi[[type]], device = "tiff",
           compression = "lzw", bg = "white")
  }
  invisible(stem)
}
