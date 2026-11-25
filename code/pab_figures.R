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
# viridis is reserved for distance from shore (see dist_col below), so that a
# colour always means the same distance in every figure. All other discrete
# variables default to Okabe-Ito
okabe_ito = unname(palette.colors(palette = "Okabe-Ito"))[-1] # drop black
pab_discrete_colour = function(...) scale_colour_manual(values = okabe_ito, ...)
pab_discrete_fill   = function(...) scale_fill_manual(values = okabe_ito, ...)

# fixed colour per distance from shore: viridis over all examined positions,
# cut before the bright yellow end so it stays visible on light grey backgrounds
# pos: distances from shore (km), must be a subset of `all`
dist_col = function(pos, all = positions_examined) {
  stopifnot(all(pos %in% all))
  viridisLite::viridis(length(all), end = 0.85)[match(pos, all)]
}
# every variable gets its own hue family, so figures never suggest a link
# between e.g. a sampling rate and a distance from shore:
#   distance from shore: viridis (purple - blue - green), see dist_col
#   sampling rate:       yellow-orange to brown (sequential, ColorBrewer YlOrBr)
#   extinction scenario: grey for the constant (baseline) scenario, pink to
#                        magenta for the systems tract scenarios (ColorBrewer RdPu)
#   organism (niche):    black and greys, with linetypes as redundant cue
# rates: sampling rates, colours ordered from low (light) to high (dark)
rate_col = function(rates) {
  colorRampPalette(c("#FEC44F", "#FE9929", "#EC7014",
                     "#CC4C02", "#993404", "#662506"))(length(rates))
}
scen_col = c(constant = "grey60",
             HST = "#FA9FB5",
             RST = "#F768A1",
             LST = "#DD3497",
             TST = "#AE017E")
org_col = c("black", "grey35", "grey60")
#   geometry:            dark red (platform) and light red (ramp)
geom_col = c(pl = "#A50F15", ra = "#FB6A4A")
geom_labels = c(pl = "Platform", ra = "Ramp")
#   statistics along distance: olive to khaki, linetypes as redundant cue
#                        (quartiles share a colour, differ by linetype)
stat_col = c(max = "#4F4F00", median = "#8F8F00", quant_1 = "#BDB76B", quant_3 = "#BDB76B")
stat_lty = c(max = "solid", median = "solid", quant_1 = "dashed", quant_3 = "dotted")
stat_labels = c(max = "Maximum", median = "Median", quant_1 = "1st Quartile", quant_3 = "3rd Quartile")

# discrete scales for distance from shore. Factor levels must be in the order of
# pos. drop = FALSE keeps the colours fixed when a distance is absent from the data
scale_colour_dist = function(pos, ...) scale_colour_manual(values = dist_col(pos), drop = FALSE, ...)
scale_fill_dist   = function(pos, ...) scale_fill_manual(values = dist_col(pos), drop = FALSE, ...)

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
