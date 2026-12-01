library(admtools)
library(StratPal)
library(configr)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tomledit)
library(ggpubr)
library(ggridges)

#### Load data ####
source("code/load_data_and_constants.R")
source("code/pab_figures.R")

#### Figure defaults (Paleobiology guidelines) ####
theme_set(theme_pab())
options(ggplot2.discrete.colour = pab_discrete_colour,
        ggplot2.discrete.fill = pab_discrete_fill,
        ggplot2.ordinal.colour = pab_discrete_colour,
        ggplot2.ordinal.fill = pab_discrete_fill)
for (g in c("line", "path", "step")) update_geom_defaults(g, list(linewidth = lw_main))

#### Figure 2: Age-depth models ####
plot_age_depth_models = function(pos, plot_st = TRUE){
  #' pos: positions of adms
  #' plot_st: plot systems tracts?
  stopifnot(any( pos %in% distances))
  st_sep_time_mod = c(-0.2,st_sep_time, 4.2)
  names = c("time", "height", "distance", "system","lty")
  df = data.frame(matrix(nrow = 0, ncol = length(names)))
  names(df) = names
  
  title_platform = "Platform"
  title_ramp = "Ramp"
  x_lab_title = "Elapsed model time [Myr]"
  y_lab_title = label_height_absolute
  legend_label = "Distance from shore"
  distances_km = paste(pos, "km")
  
  for (case in cases){
    for (i in seq_along(pos)){
      adm = adm_comb[[case]][[which(distances == pos[i])]]
      sac = sac_comb[[case]][[which(distances == pos[i])]]
      t = get_T_tp(adm)
      h = time_to_strat(t, adm, destructive = TRUE)
      destr = is.na(h)
      h_sac = sac$h
      h_sac[!destr] = NA
      df2 = data.frame(time = rep(t, 2),
                       height = c(h, h_sac),
                       distance = rep(distances_km[i], 2 * length(t)),
                       system = rep(case, 2 * length(t)),
                       lty = c(rep("A", length(t)),rep("B", length(t))))
      df = rbind(df, df2)
    }
  }
  df$distance = factor(df$distance, levels = distances_km)
  df$system = factor(df$system)
  
  plot_system = function(case, title){
    df_case = df |> filter(system == case)
    p = ggplot(df_case, aes(x = time,
                            y = height,
                            color = distance,
                            linetype = lty))
    if (plot_st){
      # systems tract boundaries first, so they are drawn behind the age-depth models
      max_height = max(df_case$height, na.rm = TRUE)
      df_text = data.frame(time = 0.5* (head(st_sep_time_mod, -1) + tail(st_sep_time_mod, -1)),
                           height = rep(max_height, length(st_sep_time_mod)-1),
                           label = st_labels_en)
      p = p + geom_vline(xintercept = head(tail(st_sep_time_mod, -1), -1),
                         linetype = "dashed",
                         color = "black",
                         lwd = 0.5) +
        geom_text(data = df_text,
                  aes(x = time,y = height,label = label),
                  inherit.aes = FALSE,
                  size = st_text_size)
    }
    p + geom_line() +
      scale_colour_dist(pos) +
      labs(title = title,
           x = x_lab_title,
           y = y_lab_title,
           col = legend_label) +
      guides(linetype = "none")
  }
  p1 = plot_system("ra", title_ramp)
  p2 = plot_system("pl", title_platform)
  p3 = ggpubr::ggarrange(p2, p1, nrow = 1, ncol = 2,
                         common.legend = TRUE,
                         legend = "bottom",
                         labels = LETTERS[1:2],
                         font.label = pab_label_font)
  return(p3)
}

plot_fig2 = function(){
  p = plot_age_depth_models(pos = positions_examined,
                            plot_st = TRUE)
  pab_save(p, fig = 2, cols = 2, height = 10)
}
plot_fig2()

#### Helpers: sections side by side with correlation lines ####
# Sections are plotted side by side in one panel. Section i occupies
# [offsets[i], offsets[i] + sec_width] on the horizontal axis.

# correlation lines: systems tract boundaries, connected between sections
get_corr_lines = function(case, pos, offsets, sec_width){
  # case: "pl" or "ra"
  # pos: distances from shore of the sections
  names = c("height", "x_plot", "boundary")
  df_corr = data.frame(matrix(nrow = 0, ncol = length(names)))
  names(df_corr) = names
  for (i in seq_along(pos)){
    adm = adm_comb[[case]][[which(pos[i] == distances)]]
    h_b = time_to_strat(st_sep_time, adm, destructive = FALSE)
    df_corr = rbind(df_corr,
                    data.frame(height = rep(h_b, 2),
                               x_plot = rep(offsets[i] + c(0, sec_width), each = length(h_b)),
                               boundary = rep(seq_along(h_b), 2)))
  }
  df_corr = df_corr[order(df_corr$boundary, df_corr$x_plot), ]
  return(df_corr)
}

# correlation of the section tops (end of model time), dotted, so it is
# visible where each section stops
get_top_line = function(case, pos, offsets, sec_width){
  # case: "pl" or "ra"
  # pos: distances from shore of the sections
  h_top = sapply(pos, function(p){
    adm = adm_comb[[case]][[which(p == distances)]]
    time_to_strat(admtools::max_time(adm), adm, destructive = FALSE)
  })
  data.frame(height = rep(h_top, each = 2),
             x_plot = as.vector(sapply(offsets, function(o) o + c(0, sec_width))))
}
geom_top_line = function(case, pos, offsets, sec_width, color = "grey40"){
  geom_path(data = get_top_line(case, pos, offsets, sec_width),
            aes(x = height, y = x_plot),
            inherit.aes = FALSE,
            color = color,
            linewidth = lw_corr,
            linetype = "dotted")
}

#### Helpers: facets by a categorical variable ####
# horizontal axis of flipped facet plots with an additional tick at the top
# centre of each panel, directly below the facet label, linking panel and
# category
scale_y_facet_tick = function(...){
  scale_y_continuous(...,
                     sec.axis = dup_axis(breaks = function(lims) mean(lims),
                                         labels = NULL,
                                         name = NULL))
}
# two ticks per facet: 0 and one value well inside the facet, so tick labels of
# neighbouring facets do not collide (same rule as the section plots)
breaks_facet = function(lims){
  b = scales::breaks_pretty(n = 3)(c(0, lims[2]))
  unique(c(0, max(b[b <= 0.7 * lims[2]])))
}
labels_facet = function(x) format(x, drop0trailing = TRUE, trim = TRUE)
theme_facet_tick = function(){
  theme(strip.placement = "outside")
}

# systems tract labels, each placed in the section where that systems tract
# is thickest (best readable)
get_st_labels = function(case, pos, offsets, sec_width){
  # case: "pl" or "ra"
  # pos: distances from shore of the sections
  h_mat = sapply(pos, function(p){
    adm = adm_comb[[case]][[which(p == distances)]]
    time_to_strat(c(0, st_sep_time, 4), adm, destructive = FALSE)
  }) # rows: boundaries, columns: sections
  thickness = apply(h_mat, 2, diff) # rows: systems tracts, columns: sections
  i = apply(thickness, 1, which.max)
  mid = 0.5 * (head(h_mat, -1) + tail(h_mat, -1))
  data.frame(height = mid[cbind(seq_along(i), i)],
             x_plot = offsets[i] + sec_width,
             label = st_labels_en)
}

#### Figure 3: Water depth in the stratigraphic domain ####
plot_wd_strat_domain = function(pos = seq(3, 21, by = 3)){
  # pos: distance from shore for plot
  stopifnot(all(pos %in% distances))
  names = c("wd", "height", "distance", "system")
  df = data.frame(matrix(nrow = 0, ncol = length(names)))
  names(df) = names
  
  distances_km  = paste(pos, "km")
  sampling_distance_m = 1 # m
  for (case in names(wd_comb)){
    for (i in seq_along(pos)){
      adm = adm_comb[[case]][[which(pos[i] == distances)]]
      wd = wd_comb[[case]][[which(pos[i] == distances)]]
      h = seq(admtools::min_height(adm), admtools::max_height(adm), by = sampling_distance_m)
      t = strat_to_time(h, adm)
      wds = approx(x = wd$t, y = wd$wd, xout = t)$y
      df2 = data.frame(wd = wds,
                       height = h,
                       distance = rep(distances_km[i], length(h)),
                       system = rep(case, length(h)))
      df = rbind(df, df2)
    }
  }
  df$distance = factor(df$distance, levels = distances_km)
  df = df |> filter(!is.na(wd))
  
  # sections are plotted side by side in one panel. Each section occupies
  # [offset, offset + sec_width] on the horizontal axis, where the water depth
  # is mapped on linear scale. Offsets are 0, 1, 2, ... (one per section)
  sec_width = 0.75
  wd_lim = range(df$wd)
  wd_lim = wd_lim + c(-0.05, 0.05) * diff(wd_lim)
  to_panel = function(wd, offset){
    offset + sec_width * (wd - wd_lim[1]) / diff(wd_lim)
  }
  offsets = seq_along(pos) - 1
  df$x_plot = to_panel(df$wd, as.integer(df$distance) - 1)
  
  # per section axis ticks for the water depth
  tick_vals = scales::breaks_pretty(n = 3)(wd_lim)
  tick_vals = tick_vals[tick_vals >= wd_lim[1] & tick_vals <= wd_lim[2]]
  tick_pos = as.vector(sapply(offsets, function(o) to_panel(tick_vals, o)))
  tick_labs = rep(as.character(tick_vals), length(offsets))
  # section backgrounds
  df_sec = data.frame(ymin = offsets, ymax = offsets + sec_width)
  
  plot_system = function(case, title){
    df |>
      filter(system == case) |>
      ggplot(aes(x = height, y = x_plot, color = distance)) +
      geom_rect(data = df_sec,
                aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
                inherit.aes = FALSE,
                fill = "grey92") +
      geom_path(data = get_corr_lines(case, pos, offsets, sec_width),
                aes(x = height, y = x_plot, group = boundary),
                inherit.aes = FALSE,
                color = "grey40",
                linewidth = lw_corr) +
      geom_top_line(case, pos, offsets, sec_width) +
      geom_hline(yintercept = to_panel(0, offsets), linetype = "dashed") + # sea level
      geom_line() +
      scale_colour_dist(pos) +
      geom_text(data = get_st_labels(case, pos, offsets, sec_width),
                aes(x = height, y = x_plot, label = label),
                inherit.aes = FALSE,
                hjust = 1.1,
                size = st_text_size) +
      coord_flip() +
      scale_y_continuous(breaks = tick_pos,
                         labels = tick_labs,
                         limits = c(-0.05, max(offsets) + sec_width + 0.05),
                         expand = c(0, 0),
                         sec.axis = dup_axis(breaks = offsets + sec_width / 2,
                                             labels = position_label_wrapped(case, pos, width = 24),
                                             name = NULL)) +
      labs(y = label_wd,
           x = "Stratigraphic height [m]",
           title = title) +
      theme(legend.position = "none",
            panel.grid = element_blank(),
            panel.background = element_rect(fill = "white"))
  }
  
  p1 = plot_system("pl", "Platform")
  p2 = plot_system("ra", "Ramp")
  p3 = ggpubr::ggarrange(p1, p2, nrow = 2, ncol = 1, labels = LETTERS[1:2],
                         font.label = pab_label_font)
  return(p3)
}
plot_fig3 = function(){
  p = plot_wd_strat_domain(pos = positions_examined)
  pab_save(p, fig = 3, cols = 2, height = 16)
}
plot_fig3()

#### Figure 4: condensation ratio ####
plot_condensation_ratio = function(pos){
  # pos: distance from shore
  stopifnot(all(pos %in% distances))
  # bin width over which condensation ratio is calculated
  bin_width_m = 4
  names = c("cond_ratio", "proportion_height", "distance", "system")
  df = data.frame(matrix(nrow = 0, ncol = length(names)))
  names(df) = names
  distances_km  = paste(pos, "km")
  for (case in names(adm_comb)){
    for (i in seq_along(distances_km)){
      adm = adm_comb[[case]][[which(pos[i] == distances)]]
      h = seq(admtools::min_height(adm), admtools::max_height(adm), by = bin_width_m)  
      adm_2 = tp_to_adm(t = c(admtools::min_time(adm), admtools::max_time(adm)),
                        h = c(admtools::min_height(adm), admtools::max_height(adm)))
      t1 = strat_to_time(h, adm) |> diff()
      t2 = strat_to_time(h, adm_2) |> diff()
      cond_ratio = t1/t2
      height = (h[1:(length(h)-1)] +  h[2:length(h)])/2
      df2 = data.frame(cond_ratio = cond_ratio,
                       height = height,
                       distance = rep(distances_km[i], length(cond_ratio)),
                       system = rep(case, length(cond_ratio)))
      df = rbind(df, df2)
    }
  }
  df$distance = factor(df$distance, levels = distances_km)
  df$system = factor(df$system)

  # sections are plotted side by side in one panel. Each section occupies
  # [offset, offset + sec_width] on the horizontal axis, where the condensation
  # ratio is mapped on log scale. Offsets are 0, 1, 2, ... (one per section)
  sec_width = 0.75
  r_lim = range(df$cond_ratio)
  r_lim[1] = 0.95 * r_lim[1]
  r_lim[2] = 1.1 * r_lim[2]
  to_panel = function(r, offset){
    offset + sec_width * (log10(r) - log10(r_lim[1])) / diff(log10(r_lim))
  }
  offsets = seq_along(pos) - 1
  df$x_plot = to_panel(df$cond_ratio, as.integer(df$distance) - 1)

  # per section axis ticks for the condensation ratio
  tick_vals = scales::breaks_log(n = 6)(r_lim)
  tick_vals = tick_vals[tick_vals >= r_lim[1] & tick_vals <= r_lim[2]]
  # section backgrounds
  df_sec = data.frame(ymin = offsets, ymax = offsets + sec_width)
  tick_pos = as.vector(sapply(offsets, function(o) to_panel(tick_vals, o)))
  tick_labs = rep(as.character(tick_vals), length(offsets))

  plot_system = function(case, title){
    df |>
      filter(system == case) |>
      ggplot(aes(x = height, y = x_plot, color = distance)) +
      geom_rect(data = df_sec,
                aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
                inherit.aes = FALSE,
                fill = "grey92") +
      geom_path(data = get_corr_lines(case, pos, offsets, sec_width),
                aes(x = height, y = x_plot, group = boundary),
                inherit.aes = FALSE,
                color = "grey40",
                linewidth = lw_corr) +
      geom_top_line(case, pos, offsets, sec_width) +
      geom_hline(yintercept = to_panel(1, offsets), linetype = "dashed") +
      geom_step(direction = "mid") +
      scale_colour_dist(pos) +
      geom_text(data = get_st_labels(case, pos, offsets, sec_width),
                aes(x = height, y = x_plot, label = label),
                inherit.aes = FALSE,
                hjust = 1.1,
                size = st_text_size) +
      coord_flip() +
      scale_y_continuous(breaks = tick_pos,
                         labels = tick_labs,
                         limits = c(-0.05, max(offsets) + sec_width + 0.05),
                         expand = c(0, 0),
                         sec.axis = dup_axis(breaks = offsets + sec_width / 2,
                                             labels = position_label_wrapped(case, pos, width = 24),
                                             name = NULL)) +
      labs(y = "Condensation ratio [-]",
           x = "Stratigraphic height [m]",
           title = title) +
      theme(legend.position = "none",
            panel.grid = element_blank(),
            panel.background = element_rect(fill = "white"),
            # keep the y axis title clear of the tick labels
            axis.title.y = element_text(margin = margin(r = 6)))
  }

  p1 = plot_system("pl", "Platform")
  p2 = plot_system("ra", "Ramp")
  p3 = ggpubr::ggarrange(p1, p2, nrow = 2, ncol = 1, labels = LETTERS[1:2],
                         font.label = pab_label_font)
  return(p3)
}

plot_fig4 = function(){
  p = plot_condensation_ratio(pos = positions_examined)
  pab_save(p, fig = 4, cols = 2, height = 16)
}
plot_fig4()

#### Figure 6: Abundance bias on last occurrences ####
plot_lo_by_rate = function(case, pos, rates, title, plot_st = TRUE){
  # case: "ra" or "pl", which simulation?
  # pos: distance from shore (in km)
  # rates: numeric vector, rate of foss. occ per Myr for each taxon
  # title: title for plot
  # plot_st: plot systems tracts?
  stopifnot(case %in% cases)
  stopifnot(pos %in% distances)
  # no of extinctions observed
  n_locc = n_ext
  
  y_axis_label = "Stratigraphic height [m]"
  legend_title = "Sampling rate [fossils/Myr]"
  x_axis_label = "Sampling rate [fossils/Myr]"
  title = title
  
  names = c("l_occ_h","rate")
  df = data.frame(matrix(nrow = 0, ncol = length(names)))
  names(df) = names
  
  adm = adm_comb[[case]][[which(pos == distances)]]
  
  for (j in seq_along(rates)){
    rate = rates[j]
    t_ext = p3(1, from = min_time(adm), to = max_time(adm), n = n_ext)
    l_occ_h = rep(NA, length(t_ext))
    if (is.finite(rate)){
      for (i in seq_along(t_ext)){
        x = last_occ(t_ext = t_ext[i], rate, adm = adm)
        l_occ_h[i] = x["h"]
      }
    }
    if (is.infinite(rate)){ # special case: infinate rate -> directly transform last occ 
      l_occ_h = time_to_strat(t_ext, adm, destructive = FALSE)
    }
    df = rbind(df,
               data.frame(l_occ_h = l_occ_h,
                          rate = rep(rate, length(l_occ_h))))
  }
  rate_labels = ifelse(is.finite(rates), as.character(rates), "∞")
  df$rate = factor(df$rate, levels = rates, labels = rate_labels)

  # one facet per sampling rate, histogram of last occurrence heights as
  # proportion of last occurrences per rate (same layout as Figure 7)
  p1 = df |>
    filter(is.finite(l_occ_h)) |>
    ggplot(aes(x = l_occ_h, fill = rate)) +
    geom_histogram(aes(y = after_stat(density * width)),
                   breaks = seq(0, admtools::max_height(adm), length.out = 30),
                   color = "black",
                   linewidth = 0.2) +
    scale_fill_manual(values = rate_col(rates), drop = FALSE)

  if (plot_st){
    st_sep_time_mod = c(0,st_sep_time, 4)
    st_sep_strat = time_to_strat(st_sep_time_mod, adm, destructive = FALSE)
    st_pres = !(diff(st_sep_strat) == 0)
    st_names_used = st_labels_en[st_pres]
    st_sep_strat_used = st_sep_strat[st_pres]
    # systems tract labels, shown in the first facet only
    df_text = data.frame(time = 0.5* (head(st_sep_strat_used, -1) + tail(st_sep_strat_used, -1)),
                         label = st_names_used,
                         rate = factor(rate_labels[1], levels = rate_labels))

    p1 = p1 +
      geom_vline(xintercept = st_sep_strat_used[2:(length(st_sep_strat_used)-1)],
                 linetype = "dashed",
                 color = "black") +
      geom_text(data = df_text,
                aes(x = time,
                    y = Inf,
                    label = label),
                hjust = 1.1,
                inherit.aes = FALSE,
                size = st_text_size)
  }
  p1 = p1 +
    facet_wrap(~rate, nrow = 1) +
    coord_flip() +
    scale_y_facet_tick(breaks = breaks_facet, labels = labels_facet) +
    labs(title = title,
         subtitle = legend_title,
         x = y_axis_label,
         y = "Proportion of last occurrences") +
    theme(legend.position = "none",
          plot.subtitle = element_text(hjust = 0.5, face = "italic")) +
    theme_facet_tick()
  return(p1)
}

plot_fig6 = function(seed){
  set.seed(seed)
  p = plot_lo_by_rate(case = "pl",
                      pos = positions_examined[3], 
                      rates = rates_used,
                      title = lo_title("pl", positions_examined[3]))
  pab_save(p, fig = 6, cols = 2, height = 10)
}
plot_fig6(seed = seed_main + 5)

#### Figure 7: Extinctions by systems tract ####
plot_ext_scenario_comparison = function(rate, dist, case, title){
  # rate: rate of fossil occurrences per Myr for each taxon
  # dist: distance from shore
  # case: "ra" or "pl", which simulation?
  # title: plot title
  stopifnot(dist %in% distances)
  stopifnot(case %in% cases)
  
  n_locc = n_ext
  
  names = c("ext_scen", "case", "dist", "l_occ_h")
  df = data.frame(matrix(nrow = 0, ncol = length(names)))
  names(df) = names
  
  for (scen in names(ext_scen)){
    f = ext_scen[[scen]]
    adm = adm_comb[[case]][[which(distances == dist)]]
    t_ext = p3_var_rate(x = f,
                        from = admtools::min_time(adm),
                        to = admtools::max_time(adm),
                        n = n_locc,
                        f_max = 25)
    l_occ_h = rep(NA, length(t_ext))
    for (j in 1:length(t_ext)){
      l_occ = last_occ(t_ext = t_ext[j],
                       rate = rate,
                       adm = adm)
      l_occ_h[j] = l_occ["h"]
    }
    df2 = data.frame(ext_scen = rep(scen, length(l_occ_h)),
                     case = rep(case, length(l_occ_h)),
                     dist = rep(dist, length(l_occ_h)),
                     l_occ_h = l_occ_h)
    df = rbind(df, df2)
  }
  df$case = factor(df$case)
  df$ext_scen = factor(df$ext_scen,
                       levels = c("constant", "HST", "RST", "LST", "TST"),
                       ordered = TRUE)
  
  st_sep_time_mod = c(0,st_sep_time, 4)
  st_sep_strat = time_to_strat(st_sep_time_mod, adm, destructive = FALSE)
  st_pres = !(diff(st_sep_strat) == 0)
  st_names = st_labels_en
  st_names_used = st_names[st_pres]
  st_sep_strat_used = st_sep_strat[st_pres]
  # systems tract labels, shown in the first facet only
  df_text = data.frame(time = 0.5* (head(st_sep_strat_used, -1) + tail(st_sep_strat_used, -1)),
                       label = st_names_used,
                       ext_scen = factor("constant",
                                         levels = levels(df$ext_scen),
                                         ordered = TRUE))

  scen_labels = c("constant" = "Constant",
                  "HST" = "HST",
                  "RST" = "RST",
                  "LST" = "LST",
                  "TST" = "TST")

  p = df |>
    filter(!is.na(l_occ_h)) |>
    ggplot(aes(x = l_occ_h, fill = ext_scen)) +
    # frequency: proportion of last occurrences per scenario in each bin
    geom_histogram(aes(y = after_stat(density * width)),
                   breaks = seq(0, admtools::max_height(adm), length.out = 30),
                   color = "black",
                   linewidth = 0.2) +
    geom_vline(xintercept = tail(head(st_sep_strat_used, -1),-1),
               linetype = "dashed",
               color = "black") +
    geom_text(data = df_text,
              aes(x = time,
                  y = Inf,
                  label = label),
              hjust = 1.1,
              size = st_text_size,
              inherit.aes = FALSE) +
    facet_wrap(~ext_scen,
               nrow = 1,
               labeller = as_labeller(scen_labels)) +
    scale_fill_manual(values = scen_col) +
    coord_flip() +
    scale_y_facet_tick(breaks = breaks_facet, labels = labels_facet) +
    labs(title = title,
         subtitle = "Extinction scenario",
         y = "Proportion of last occurrences",
         x = "Stratigraphic height [m]",
         fill = "Extinction scenario") +
    theme(legend.position = "none",
          plot.subtitle = element_text(hjust = 0.5, face = "italic")) +
    theme_facet_tick()
  return(p)
}

plot_fig7 = function(seed){
  set.seed(seed)
  rate = systract_com_rate # sampling rate
  p1 = plot_ext_scenario_comparison(rate = rate,
                                    dist = positions_examined[1],
                                    case = "pl",
                                    title = lo_title("pl", positions_examined[1], wrap = TRUE))
  p2 = plot_ext_scenario_comparison(rate = rate,
                                    dist = positions_examined[3],
                                    case = "pl",
                                    title = lo_title("pl", positions_examined[3], wrap = TRUE))
  p3 = plot_ext_scenario_comparison(rate = rate,
                                    dist = positions_examined[1],
                                    case = "ra",
                                    title = lo_title("ra", positions_examined[1], wrap = TRUE))
  p4 = plot_ext_scenario_comparison(rate = rate,
                                    dist = positions_examined[3],
                                    case = "ra",
                                    title = lo_title("ra", positions_examined[3], wrap = TRUE))
  p = ggpubr::ggarrange(p1,
                        p2,
                        p3,
                        p4,
                        ncol = 2,
                        nrow = 2,
                        labels = LETTERS[1:4],
                font.label = pab_label_font)
  pab_save(p, fig = 7, cols = 2, height = 20)
}
plot_fig7(seed = seed_main + 6)

#### Figure 8: Spatial correlation of extinction scenarios ####
plot_spat_corr_ext = function(rate, 
                              case, 
                              ext_sce,
                              pos,
                              plot_st = TRUE,
                              plot_txt = TRUE,
                              name_loc = FALSE){
  # rate: rate of foss. occ per Myr for each taxon
  # case: simulation case
  # ext_sce: extinction scenario
  # pos: distances from shore
  # plot_st: plot systems tracts?
  # plot_txt: plot systems tracts annotations?
  # name_loc: label sections with the location names (Table 3) instead of
  #   only the distance (needs a full width panel)
  stopifnot(all(pos %in% distances))
  stopifnot(case %in% cases)
  stopifnot(ext_sce %in% names(ext_scen))
  ext_s = ext_scen[[ext_sce]]
  
  n_locc = n_ext
  
  names = c("dist", "l_occ_h")
  df = data.frame(matrix(nrow = 0, ncol = length(names)))
  names(df) = names
  
  for (dist in pos){
    f = ext_s
    adm = adm_comb[[case]][[which(distances == dist)]]
    t_ext = p3_var_rate(x = f,
                        from = admtools::min_time(adm),
                        to = admtools::max_time(adm),
                        n = n_locc,
                        f_max = 25)
    l_occ_h = rep(NA, length(t_ext))
    for (j in 1:length(t_ext)){
      l_occ = last_occ(t_ext = t_ext[j],
                       rate = rate,
                       adm = adm)
      l_occ_h[j] = l_occ["h"]
    }
    df2 = data.frame(dist = rep(dist, length(l_occ_h)),
                     l_occ_h = l_occ_h)
    df = rbind(df, df2)
  }
  df$dist = factor(df$dist, levels = pos, ordered = TRUE)
  df = df |> filter(!is.na(l_occ_h))

  # histograms of last occurrence heights, frequency per section. Sections are
  # plotted side by side, bars of section i start at offsets[i]
  sec_width = 0.75
  offsets = seq_along(pos) - 1
  n_bins = 40
  h_max = max(sapply(pos, function(p) admtools::max_height(adm_comb[[case]][[which(distances == p)]])))
  breaks = seq(0, h_max, length.out = n_bins + 1)
  df_hist = bind_rows(lapply(seq_along(pos), function(i){
    h = df$l_occ_h[df$dist == pos[i]]
    counts = hist(h, breaks = breaks, plot = FALSE)$counts
    data.frame(h_lower = head(breaks, -1),
               h_upper = tail(breaks, -1),
               freq = counts / length(h),
               offset = offsets[i],
               dist = factor(pos[i], levels = pos, ordered = TRUE))
  }))
  # per section frequency axis
  # two ticks per section: 0 and one value inside the section, so labels of
  # neighbouring sections do not collide
  b = scales::breaks_pretty(n = 2)(c(0, max(df_hist$freq)))
  f_top = max(c(b, df_hist$freq))
  tick_vals = c(0, b[length(b) - 1])
  to_panel = function(f, offset) offset + sec_width * f / f_top
  tick_pos = as.vector(sapply(offsets, function(o) to_panel(tick_vals, o)))
  tick_labs = rep(as.character(tick_vals), length(offsets))
  df_sec = data.frame(ymin = offsets, ymax = offsets + sec_width)

  p = ggplot() +
    geom_rect(data = df_sec,
              aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
              fill = "grey92") +
    geom_rect(data = df_hist |> filter(freq > 0),
              aes(xmin = h_lower,
                  xmax = h_upper,
                  ymin = offset,
                  ymax = to_panel(freq, offset),
                  fill = dist),
              color = "black",
              linewidth = 0.2)
  if (plot_st){
    p = p + geom_path(data = get_corr_lines(case, pos, offsets, sec_width),
                      aes(x = height, y = x_plot, group = boundary),
                      color = "grey20",
                      linewidth = lw_corr) +
      geom_top_line(case, pos, offsets, sec_width, color = "grey20")
  }
  if (plot_txt){
    p = p + geom_text(data = get_st_labels(case, pos, offsets, sec_width),
                      aes(x = height, y = x_plot, label = label),
                      hjust = 1.1,
                      size = st_text_size)
  }
  p = p +
    coord_flip() +
    scale_y_continuous(breaks = tick_pos,
                       labels = tick_labs,
                       limits = c(-0.05, max(offsets) + sec_width + 0.05),
                       expand = c(0, 0),
                       sec.axis = dup_axis(breaks = offsets + sec_width / 2,
                                           labels = if (name_loc) position_label_wrapped(case, pos, width = 24) else paste(pos, "km"),
                                           name = if (name_loc) NULL else "Distance from shore")) +
    scale_fill_dist(pos) +
    labs(y = "Proportion of last occurrences",
         x = "Stratigraphic height [m]",
         fill = "Distance from shore [km]") +
    theme(legend.position = "none",
          panel.grid = element_blank(),
          panel.background = element_rect(fill = "white"))
  return(p)
}

plot_fig8 = function(seed){
  set.seed(seed)
  rate = 10
  p1 = plot_spat_corr_ext(rate = rate,
                          case = "pl",
                          ext_sce = "LST",
                          pos = positions_examined,
                          name_loc = TRUE) +
    labs(title = "Platform")
  p2 = plot_spat_corr_ext(rate = rate,
                          case = "ra",
                          ext_sce = "LST",
                          pos = positions_examined,
                          name_loc = TRUE) +
    labs(title = "Ramp")
  p = ggpubr::ggarrange(p1, p2, nrow = 2, ncol = 1, labels = LETTERS[1:2],
                         font.label = pab_label_font)
  pab_save(p, fig = 8, cols = 2, height = 16)
}
plot_fig8(seed = seed_main + 7)

#### Figure 10: Range offset ####
plot_range_offset = function(seed){
  set.seed(seed)
  get_range_offset = function(case, pos){
    index = which(pos == distances)
    t_ext = p3(100, from = 0, to = 4, n = 1)
    sampling_rate = 10^runif(1, min = log10(2), max = 2)
    wd_opt = runif(1, min = 0, max = 120)
    wd_tol = rgamma(1, shape = 1, scale  = 10) # water depth tolerance, mean 10, variance 100
    
    niche = snd_niche(opt = wd_opt,
                      tol = wd_tol,
                      cutoff_val = 0)
    wd_change = approxfun(x = wd_comb[[case]][[index]]$t, y = wd_comb[[case]][[index]]$wd)
    x = range_offset(t_ext = t_ext,
                     rate = sampling_rate,
                     adm = adm_comb[[case]][[index]],
                     niche = niche,
                     gc = wd_change)
    return(x)
  }
  
  names = c("case", "dist", "ro", "roh")
  df_ro = data.frame(matrix(nrow = 0, ncol = length(names)))
  names(df_ro) = names
  n = 1000
  for (case in cases){
    for (pos in positions_examined){
      ro = c()
      roh = c()
      while (length(ro) < n){
        x = get_range_offset(case, pos)
        if (!is.na(x["t"])){
          ro = c(ro, x["t"])
          roh = c(roh, x["h"])
        }
      }
      df2 = data.frame(case = rep(case, n),
                       dist = rep(pos, n),
                       ro = unname(ro),
                       roh = unname(roh))
      df_ro = rbind(df_ro, df2)
    }
  }
  ro_axis_label = "Temporal range offset [Myr]"
  roh_axis_label = "Stratigraphic range offset [m]"
  # violins per location, labelled with the location names (Table 3); the
  # names are long, so the labels are set at an angle
  loc_labels = function(case_sel){
    # wrap the name only; the distance is kept in one piece, on the last
    # line of the name if it fits, otherwise on a line of its own
    width = 22
    mapply(function(n, d){
      l = strwrap(n, width)
      k = length(l)
      d = paste0("(", d, " km)")
      if (nchar(l[k]) + 1 + nchar(d) <= width) l[k] = paste(l[k], d) else l = c(l, d)
      paste(l, collapse = "
")
    }, position_names[[case_sel]], positions_examined, USE.NAMES = FALSE)
  }
  plot_ro = function(case_sel, var, title, y_label){
    df_ro |>
      mutate(dist = factor(dist, levels = positions_examined)) |>
      filter(case == case_sel) |>
      ggplot(aes(x = dist, y = .data[[var]], fill = dist)) +
      geom_violin() +
      scale_fill_dist(positions_examined) +
      geom_boxplot(width = 0.1,
                   outlier.shape = NA) +
      scale_x_discrete(labels = loc_labels(case_sel)) +
      labs(title = title,
           y = y_label,
           x = NULL) +
      theme(legend.position = "none",
            axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
            # keep the y axis title clear of the tick labels
            axis.title.y = element_text(margin = margin(r = 6)))
  }
  p1 = plot_ro("pl", "ro", "Platform", ro_axis_label)
  p2 = plot_ro("ra", "ro", "Ramp", ro_axis_label)
  p3 = plot_ro("pl", "roh", "Platform", roh_axis_label) + ylim(0, 120)
  p4 = plot_ro("ra", "roh", "Ramp", roh_axis_label) + ylim(0, 120)
  p = ggarrange(p1, p2, p3, p4,
                ncol = 2,
                nrow = 2,
                align = "hv",
                labels = LETTERS[1:4],
                font.label = pab_label_font)
  
  df_ro |>
    group_by(case, dist) |>
    reframe(
      across(ro,
             ~quantile(.x,
                       probs = c(0.25, 0.5, 0.75)),
             .names = "{.col}"
      ),
      quartile = c("Q1", "Median", "Q3")
    ) |>
    mutate(across(c(ro), function(x) round(x, digits = 2))) |>
    write.csv("data/range_offset_temp_stats.csv")
  
  df_ro |>
    group_by(case, dist) |>
    reframe(
      across(roh,
             ~quantile(.x,
                       probs = c(0.25, 0.5, 0.75)),
             .names = "{.col}"
      ),
      quartile = c("Q1", "Median", "Q3")
    ) |>
    mutate(across(c(roh), function(x) round(x, digits = 1))) |>
    write.csv("data/range_offset_strat_stats.csv")
  return(p)
}

pab_save(plot_range_offset(seed_main + 37), fig = 10, cols = 2, height = 18)

#### Figure 11: Sampling probability vs. water depth and stratigraphic height ####
plot_sampling_prob = function(niche_list, wd_min = -3, wd_res = 0.1, h_res = 1.2){
  case_labels = c(pl = "Platform", ra = "Ramp")
  
  # Panel A: sampling probability vs water depth
  wd_max = max(c(sapply(wd_pl, function(x) max(x$wd)),
                 sapply(wd_ra, function(x) max(x$wd))))
  wds = seq(from = wd_min, to = wd_max, by = wd_res)
  df_wd = bind_rows(lapply(names(niche_list), function(n)
    data.frame(wd = wds,
               sampling_prob = niche_list[[n]](wds),
               name = factor(n, levels = names(niche_list)))))
  # black / greys, with linetype as redundant cue (colours are reserved for
  # distance, sampling rate and extinction scenario)
  org_cols = org_col
  p_wd = ggplot(df_wd, aes(x = wd, y = sampling_prob, colour = name, linetype = name)) +
    geom_line() +
    scale_colour_manual(values = org_cols) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Water depth [m]",
         y = "Sampling probability",
         colour = "Organism",
         linetype = "Organism")
  
  # Panels B and C: sampling probability vs stratigraphic height. Sections are
  # plotted side by side in one panel (as in Figure 4). Each section occupies
  # [offset, offset + sec_width], where the sampling probability is mapped on
  # linear scale
  pos = positions_examined
  sec_width = 0.75
  offsets = seq_along(pos) - 1
  # probability 1 is placed at 70 % of the section width, leaving room for the
  # systems tract labels at the right edge
  p_top = 1 / 0.7
  to_panel = function(p, offset) offset + sec_width * p / p_top
  tick_vals = c(0, 0.5, 1)
  tick_pos = as.vector(sapply(offsets, function(o) to_panel(tick_vals, o)))
  tick_labs = rep(c("0", "0.5", "1"), length(offsets))
  df_sec = data.frame(ymin = offsets, ymax = offsets + sec_width)
  
  get_sampling_prob = function(case){
    bind_rows(lapply(seq_along(pos), function(i){
      idx = which(distances == pos[i])
      adm = adm_comb[[case]][[idx]]
      wd_loc = wd_comb[[case]][[idx]]
      wd_fun = approxfun(x = wd_loc$t, y = wd_loc$wd, rule = 2)
      h_sampled = seq(from = 0.5 * h_res, to = admtools::max_height(adm), by = h_res)
      wd_at_h = h_sampled |> strat_to_time(adm) |> wd_fun()
      bind_rows(lapply(names(niche_list), function(n)
        data.frame(height = h_sampled,
                   x_plot = to_panel(niche_list[[n]](wd_at_h), offsets[i]),
                   section = pos[i],
                   name = factor(n, levels = names(niche_list)))))
    }))
  }
  
  plot_system = function(case){
    get_sampling_prob(case) |>
      ggplot(aes(x = height, y = x_plot, colour = name, linetype = name,
                 group = interaction(name, section))) +
      geom_rect(data = df_sec,
                aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
                inherit.aes = FALSE,
                fill = "grey92") +
      geom_path(data = get_corr_lines(case, pos, offsets, sec_width),
                aes(x = height, y = x_plot, group = boundary),
                inherit.aes = FALSE,
                color = "grey40",
                linewidth = lw_corr) +
      geom_top_line(case, pos, offsets, sec_width) +
      geom_line() +
      scale_colour_manual(values = org_cols) +
      geom_text(data = get_st_labels(case, pos, offsets, sec_width),
                aes(x = height, y = x_plot, label = label),
                inherit.aes = FALSE,
                hjust = 1.1,
                size = st_text_size) +
      coord_flip() +
      scale_y_continuous(breaks = tick_pos,
                         labels = tick_labs,
                         limits = c(-0.05, max(offsets) + sec_width + 0.05),
                         expand = c(0, 0),
                         sec.axis = dup_axis(breaks = offsets + sec_width / 2,
                                             labels = position_label_wrapped(case, pos, width = 24),
                                             name = NULL)) +
      labs(y = "Sampling probability [-]",
           x = "Stratigraphic height [m]",
           colour = "Organism",
           title = case_labels[[case]]) +
      theme(legend.position = "none",
            panel.grid = element_blank(),
            panel.background = element_rect(fill = "white"))
  }
  
  leg = get_legend(p_wd + theme(legend.position = "bottom"))
  row1 = ggarrange(NULL, p_wd, NULL, nrow = 1, widths = c(1, 3, 1), legend = "none")
  row2 = plot_system("pl")
  row3 = plot_system("ra")
  p = ggarrange(row1, row2, row3,
                ncol = 1,
                nrow = 3,
                heights = c(1, 1.2, 1.2),
                labels = c("A", "B", "C"),
                font.label = pab_label_font,
                common.legend = TRUE,
                legend.grob = leg,
                legend = "bottom")
  return(p)
}

plot_fig11 = function(){
  niche_list = list("Stenotopic" = snd_niche(opt = 3, tol = 10, cutoff_val = 0),
                    "Mesotopic" = snd_niche(opt = 20, tol = 20, cutoff_val = 0),
                    "Eurytopic" = snd_niche(opt = 50, tol = 40, cutoff_val = 0))
  pab_save(plot_sampling_prob(niche_list = niche_list), fig = 11, cols = 2, height = 24)
}
plot_fig11()




#### Supp Figure 5: Sedimentation rates ####
plot_sed_rate = function(pos = positions_examined,
                         subset = 100,
                         plot_st = TRUE){
  # pos: distances from shore
  # subset: integer, how many steps of the original time increment are combined. Effectively temporal resolutions
  # plot_st: plot systems tracts?
  
  ext_factor = 1.1
  st_sep_time_mod = c(-0.2, st_sep_time, 4.2)
  
  names = c("t", "s", "pos", "case")
  df = data.frame(matrix(nrow = 0, ncol = length(names)))
  names(df) = names
  
  for (case in cases){
    for (i in seq_along(pos)){
      adm = adm_comb[[case]][[which(pos[i] == distances)]]
      t = get_T_tp(adm)
      h = get_L_tp(adm)
      sel = seq(1, length(t), by = subset)
      h_sel = h[sel]
      t_sel = t[sel]
      t_midpoint = 0.5 * (tail(t_sel,-1) + head(t_sel, -1))
      sed = diff(h_sel)/diff(t_sel)
      df = rbind(df,
                 data.frame(t = t_midpoint,
                            s = sed,
                            pos = rep(paste(pos[i], "km"), length(sed)),
                            case = rep(case, length(sed))))
    }
  }
  df$case = factor(df$case)
  df$pos = factor(df$pos, levels = paste(pos, "km"))
  ylim = range(df$s)
  p1 = df |>
    filter(case == "pl") |>
    ggplot(aes(x = t, y = s, color = pos)) +
    geom_step(direction = "mid") +
    scale_colour_dist(pos) +
    labs(x = label_time_emt,
         y = "Sedimentation rate [m/Myr]",
         title = "Platform",
         color = "Distance from shore") +
    ylim(ext_factor * ylim) +
    # keep the y axis title clear of the tick labels
    theme(axis.title.y = element_text(margin = margin(r = 6)))
  
  if (plot_st){
    max_sed = max(ylim)
    df_text = data.frame(time = 0.5* (head(st_sep_time_mod, -1) + tail(st_sep_time_mod, -1)),
                         height = rep(1.05 * max_sed, length(st_sep_time_mod)-1),
                         label = st_labels_en)
    p1 = p1 +
      geom_vline(xintercept = head(tail(st_sep_time_mod, -1),-1),
                 linetype = "dashed",
                 color = "black",
                 lwd = 0.5) +
      geom_text(data = df_text,
                aes(x = time,
                    y = height,
                    label = label),
                inherit.aes = FALSE,
                size = st_text_size)
  }
  
  p2 = df |>
    filter(case == "ra") |>
    ggplot(aes(x = t, y = s, color = pos)) +
    geom_step(direction = "mid") +
    scale_colour_dist(pos) +
    labs(x = label_time_emt,
         y = "Sedimentation rate [m/Myr]",
         title = "Ramp",
         color = "Distance from shore") +
    ylim(ext_factor * ylim) +
    # keep the y axis title clear of the tick labels
    theme(axis.title.y = element_text(margin = margin(r = 6)))
  if (plot_st){
    max_sed = max(ylim)
    df_text = data.frame(time = 0.5* (head(st_sep_time_mod, -1) + tail(st_sep_time_mod, -1)),
                         height = rep(1.05 * max_sed, length(st_sep_time_mod)-1),
                         label = st_labels_en)
    p2 = p2 +
      geom_vline(xintercept = head(tail(st_sep_time_mod, -1),-1),
                 linetype = "dashed",
                 color = "black",
                 lwd = 0.5) +
      geom_text(data = df_text,
                aes(x = time,
                    y = height,
                    label = label),
                inherit.aes = FALSE,
                size = st_text_size)
  }
  
  p3 = ggarrange(p1,
                 p2, 
                 nrow = 1,
                 ncol = 2,
                 common.legend = TRUE,
                 legend = "bottom",
                 labels = LETTERS[1:2], font.label = pab_label_font)
  return(p3)
  
}

plot_sfig5 = function(){
  p = plot_sed_rate()
  pab_save(p, fig = "S5", cols = 2, height = 10, dir = "figs/sm")
}

plot_sfig5()

#### Supp Figure 6: Incompleteness, gap statistics, and gap distribution ####
plot_completeness = function(){
  
  names = c("dist", "case", "comp")
  df = data.frame( matrix(nrow = 0, ncol = length(names)))
  names(df) = names
  
  for (case in names(adm_comb)){
    for (i in seq_along(distances)){
      adm = adm_comb[[case]][[i]]
      comp = get_completeness(adm) * 100
      df1 = data.frame(dist = distances[i],
                       case = case,
                       comp = comp)
      df = rbind(df, df1)
    }
  }
  
  p = df |>
    ggplot(aes(x = dist, y = comp, color = case)) + 
    geom_line() +
    ylim(c(0,100)) +
    labs(x = "Distance from shore [km]",
         y = "Completeness [%]",
         title = "Stratigraphic completeness",
         color = "Geometry") +
    scale_colour_manual(values = geom_col, labels = geom_labels) +
    theme(legend.position = c(0.1, 0.8))
  return(p)
}

#### Supp Figure 6 (cont.): hiatus durations ####
plot_hiat_duration = function(pos, labels = LETTERS[1:2]){
  # pos: distances from shore
  stopifnot(all(pos %in% distances))
  
  dur_highlighted = c(0.001, 0.1, 1) # highlighted hiatus durations
  
  names = c("dist", "case", "hiat_duration")
  df = data.frame( matrix(nrow = 0, ncol = length(names)))
  names(df) = names
  
  for (case in names(adm_comb)){
    for (i in seq_along(pos)){
      adm = adm_comb[[case]][[which(pos[i] == distances)]]
      hiat = get_hiat_duration(adm)
      df1 = data.frame(dist = rep(pos[i], length(hiat)),
                       case = rep(case, length(hiat)),
                       hiat_duration = hiat)
      df = rbind(df, df1)
    }
  }
  # most distal position on top, as in the profiles; keep all positions as rows
  # in both panels (the ramp has no hiatuses at 18 km), so the rows line up
  df$dist = factor(df$dist, levels = rev(pos))
  # common log-spaced bins (10 per decade) and x range for both panels; bins
  # are centred on powers of ten so e.g. 0.001 Myr falls in a single bin
  bw = 0.1
  log_range = log10(range(df$hiat_duration))
  breaks = 10^(seq(floor(log_range[1] / bw) * bw,
                   ceiling(log_range[2] / bw) * bw + bw, by = bw) - bw / 2)

  hiat_hist = function(case_sel, title){
    df |>
      filter(case == case_sel) |>
      ggplot(aes(x = hiat_duration, fill = dist)) +
      geom_histogram(breaks = breaks, colour = "black", linewidth = lw(0.25)) +
      geom_vline(xintercept = dur_highlighted,
                 linetype = "dashed") +
      scale_fill_dist(rev(pos)) +
      scale_x_log10(limits = range(breaks), breaks = 10^(-3:0),
                    labels = c("0.001", "0.01", "0.1", "1")) +
      # one count axis per distance from shore, integer ticks
      # right: distance from shore as a categorical axis, one tick per row
      # (the row label is the facet strip next to it)
      scale_y_continuous(breaks = function(l) unique(floor(pretty(c(0, l[2]), n = 2))),
                         expand = expansion(mult = c(0, 0.1)),
                         sec.axis = sec_axis(~., breaks = function(l) mean(l),
                                             labels = NULL,
                                             name = "Distance from shore [km]")) +
      facet_grid(dist ~ ., scales = "free_y", drop = FALSE) +
      ggtitle(title) +
      labs(x = "Hiatus duration [Myr]",
           y = "Number of hiatuses") +
      theme(legend.position = "none",
            strip.placement = "outside",
            strip.text.y = element_text(angle = 0, hjust = 0,
                                        margin = margin(l = 2, r = 2)),
            strip.switch.pad.grid = unit(0, "pt"),
            axis.line.y.right = element_line(),
            axis.title.y.right = element_text(margin = margin(l = 4)),
            panel.spacing.y = unit(4, "pt"),
            # keep the y axis title clear of the tick labels
            axis.title.y = element_text(margin = margin(r = 6)))
  }
  p1 = hiat_hist("pl", "Platform")
  p2 = hiat_hist("ra", "Ramp")
  p3 = ggpubr::ggarrange(p1,
                         p2, 
                         nrow = 1,
                         ncol = 2,
                         labels = labels, font.label = pab_label_font)
  return(p3)
}

plot_sfig6 = function(){
  p1 = plot_completeness()
  p2 = plot_hiat_duration(pos = positions_examined, labels = LETTERS[2:3])
  p = ggpubr::ggarrange(p1, p2, nrow = 2, ncol = 1,
                        labels = c("A", ""), font.label = pab_label_font)
  pab_save(p, fig = "S6", cols = 2, height = 18, dir = "figs/sm")
}
plot_sfig6()

#### Supp Figure 7: Number of hiatuses and section thickness ####
plot_no_of_hiat = function(){
  
  names = c("dist", "case", "n")
  df = data.frame( matrix(nrow = 0, ncol = length(names)))
  names(df) = names
  
  for (case in names(adm_comb)){
    for (i in seq_along(distances)){
      df1 = data.frame(dist = distances[i],
                       case = case,
                       n = get_hiat_no(adm_comb[[case]][[i]]))
      df = rbind(df, df1)
    }
  }
  
  p = df |>
    ggplot(aes(x = dist, y = n, color = case)) +
    geom_line() +
    labs(title = "Number of hiatuses",
         y = "Number of hiatuses",
         x = "Distance from shore [km]",
         color = "Geometry") +
    scale_colour_manual(values = geom_col, labels = geom_labels) +
    theme(legend.position = c(0.1,0.8))
  return(p)
}

#### Supp Figure 7 (cont.): Plot section thickness ####
plot_accumulated_sediment = function(){
  subsidence_total = 80 # total subsidence in m over the 4 Myr simulated
  names = c("dist", "case", "th")
  df = data.frame( matrix(nrow = 0, ncol = length(names)))
  names(df) = names
  
  for (case in names(adm_comb)){
    for (i in seq_along(distances)){
      adm = adm_comb[[case]][[i]]
      th = get_total_thickness(adm)
      df1 = data.frame(dist = distances[i],
                       case = case,
                       th = th)
      df = rbind(df, df1)
    }
  }
  
  p = df |>
    ggplot(aes(x = dist, y = th, color = case)) +
    geom_line() +
    labs(title = "Section thickness",
         y = "Section thickness [m]",
         x = "Distance from shore [km]",
         color = "Geometry") +
    scale_colour_manual(values = geom_col, labels = geom_labels) +
    theme(legend.position = c(0.1, 0.85)) +
    ylim(c(0,max(df$th))) +
    geom_hline(data = data.frame(y = subsidence_total),
               aes(yintercept = y, linetype = "Subsidence limit")) +
    scale_linetype_manual(values = c("Subsidence limit" = "dashed"), name = NULL) +
    # geometry and subsidence limit legends close together
    theme(legend.spacing.y = unit(2, "pt"))
  return(p)
}

plot_sfig7 = function(){
  p1 = plot_no_of_hiat() + theme(legend.position = c(0.25, 0.85))
  # lower left: the only part of the panel free of data
  p2 = plot_accumulated_sediment() +
    theme(legend.position = c(0.25, 0.3),
          legend.background = element_blank())
  p = ggpubr::ggarrange(p1, p2, nrow = 1, ncol = 2,
                        labels = LETTERS[1:2], font.label = pab_label_font)
  pab_save(p, fig = "S7", cols = 2, height = 10, dir = "figs/sm")
}
plot_sfig7()

#### Supp Figure 8: Gap statistics and cumulative time vs height ####
plot_gap_statistics = function(labels = LETTERS[1:2]){
  plot_index = seq(1, length(distances), by = 5) # which indices to plot
  
  names = c("max", "quant_1", "quant_3", "median", "dist", "case")
  df = data.frame(matrix(nrow = 0, ncol = length(names)))
  names(df) = names
  
  for (case in names(adm_comb)){
    for (i in seq_along(distances[plot_index])){
      adm = adm_comb[[case]][[plot_index[i]]]
      hiat = get_hiat_duration(adm)
      df1 = data.frame(
        max = max(hiat),
        quant_1 = quantile(hiat, probs = 0.25, names = FALSE),
        quant_3 = quantile(hiat, probs = 0.75, names = FALSE),
        median = median(hiat),
        n_hiat = length(hiat),
        acc_sed = get_total_thickness(adm),
        dist = distances[plot_index[i]],
        case  = case
      )
      df = rbind(df, df1)
    }
  }
  df$max[is.infinite(df$max)] = 0
  df$quant_1[is.na(df$quant_1)] = 0
  df$quant_3[is.na(df$quant_3)] = 0
  df$median[is.na(df$median)] = 0
  
  df$case = factor(df$case)
  
  p1 = df |> 
    pivot_longer(cols = c("max", "quant_1", "quant_3", "median"),
                 names_to = "measure",
                 values_to = "value") |>
    filter(case == "ra") |>
    ggplot(aes(x = dist, y = value, color = measure, linetype = measure)) +
    geom_line() +
    labs(x = "Distance from shore [km]",
         y = "Value [Myr]",
         title = "Ramp",
         subtitle = "Hiatus statistics",
         color = "Statistic",
         linetype = "Statistic") +
    scale_colour_manual(values = stat_col, labels = stat_labels) +
    scale_linetype_manual(values = stat_lty, labels = stat_labels) +
    theme(legend.position = c(0.9, 0.8),
          # space between legend entries, so labels do not run into the next key
          legend.text = element_text(margin = margin(l = 3, r = 12)))
  p2 = df  |>
    pivot_longer(cols = c("max", "quant_1", "quant_3", "median"),
                 names_to = "measure",
                 values_to = "value") |>
    filter(case == "pl") |>
    ggplot(aes(x = dist, y = value, color = measure, linetype = measure)) +
    geom_line()  +
    labs(x = "Distance from shore [km]",
         y = "Value [Myr]",
         title = "Platform",
         subtitle = "Hiatus statistics",
         color = "Statistic",
         linetype = "Statistic") +
    scale_colour_manual(values = stat_col, labels = stat_labels) +
    scale_linetype_manual(values = stat_lty, labels = stat_labels) +
    theme(legend.position = c(0.9, 0.8),
          # space between legend entries, so labels do not run into the next key
          legend.text = element_text(margin = margin(l = 3, r = 12)))
  p3 = ggpubr::ggarrange(p2,
                         p1, 
                         ncol = 2,
                         nrow = 1, 
                         labels = labels, font.label = pab_label_font,
                         common.legend = TRUE,
                         legend = "bottom")
  return(p3)
}

#### Supp Figure 8 (cont.): Cumulative distribution of time vs height ####
plot_prop_time_vs_height = function(pos, labels = LETTERS[1:2]){
  stopifnot(all(pos %in% distances))
  
  x_label = "Proportion cumulative time [-]"
  y_label = "Proportion cumulative height [-]"
  title_platform = "Platform"
  title_ramp = "Ramp"
  legend_label = "Distance from shore"
  
  names = c("prop_time", "prop_height", "dist", "case")
  df = data.frame(matrix(nrow = 0, ncol = length(names)))
  names(df) = names
  
  for (case in names(adm_comb)){
    for (i in seq_along(pos)){
      adm = adm_comb[[case]][[which(pos[i] == distances)]]
      r = diff(get_L_tp(adm))/diff(get_T_tp(adm)) 
      r = r |> sort() |> cumsum()
      t_rel = seq_along(r)/length(r)
      df2 = data.frame(prop_time = t_rel,
                       prop_height = r/max(r),
                       dist = rep(paste(pos[i], "km"), length(t_rel)),
                       system = rep(case, length(t_rel)))
      df = rbind(df, df2)
    }
  }
  
  df$dist = factor(df$dist, ordered = TRUE, levels = paste(pos, "km"))
  df$system = factor(df$system)
  
  p1 = df |>
    filter(system == "pl") |>
    ggplot(aes(x = prop_time, y = prop_height, color = dist)) +
    geom_line() +
    scale_colour_dist(pos) +
    labs(y = y_label,
         x = x_label,
         title = title_platform,
         subtitle = "Distribution of time",
         color = legend_label) + 
    geom_segment(x = 0,
                 y = 0,
                 xend = 1,
                 yend = 1,
                 color = "black",
                 linetype = "dashed") +
    # keep the y axis title clear of the tick labels
    theme(axis.title.y = element_text(margin = margin(r = 6)))
  p2 = df |>
    filter(system == "ra" ) |>
    ggplot(aes(x = prop_time, y = prop_height, color = dist)) +
    geom_line() +
    scale_colour_dist(pos) +
    labs(y = y_label,
         x = x_label,
         title = title_ramp,
         subtitle = "Distribution of time",
         color = legend_label) + 
    geom_segment(x = 0,
                 y = 0,
                 xend = 1,
                 yend = 1,
                 color = "black",
                 linetype = "dashed") +
    # keep the y axis title clear of the tick labels
    theme(axis.title.y = element_text(margin = margin(r = 6)))
  p3 = ggpubr::ggarrange(p1, p2,  nrow = 1, ncol = 2, common.legend = TRUE, legend = "bottom", labels = labels, font.label = pab_label_font)
  return(p3)
}

plot_sfig8 = function(){
  p1 = plot_gap_statistics(labels = LETTERS[1:2])
  p2 = plot_prop_time_vs_height(pos = positions_examined, labels = LETTERS[3:4])
  p = ggpubr::ggarrange(p1, p2, nrow = 2, ncol = 1)
  pab_save(p, fig = "S8", cols = 2, height = 20, dir = "figs/sm")
}
plot_sfig8()

#### Supp Figure 12: Water depths in time domain ####
plot_wd_time_domain = function(pos, plot_st = TRUE){
  # pos: positions for water depth
  # plot_st: plot systems tracts?
  stopifnot(any( pos %in% distances))
  st_sep_time_mod = c(-0.2,st_sep_time, 4.2)
  title_platform = "Platform"
  title_ramp = "Ramp"
  x_lab_title = "Elapsed model time [Myr]"
  y_lab_title = label_wd
  legend_label = "Distance from shore"
  pos_interest = paste(pos, "km")
  
  col_names = c("wd", "t", "dist", "tag")
  df_wd = data.frame(matrix(ncol = length(col_names), nrow = 0))
  names(df_wd) = col_names
  for (case in cases){
    for (i in seq_along(pos)){
      wd = wd_comb[[case]][[which(pos[i] == distances)]]
      df_temp = data.frame(wd = wd$wd,
                           t = wd$t,
                           dist = rep(pos[i], length(wd$t)),
                           tag = rep(case, length(wd$t)))
      df_wd = rbind(df_wd, df_temp)
    }
  }
  df_wd$dist = factor(paste(df_wd$dist, "km"),
                      levels = paste(pos, "km"),
                      ordered = TRUE)
  
  p1 = df_wd |>
    filter(tag == "ra") |>
    ggplot( aes(x = t, y = wd, color = dist)) + 
    geom_line() +
    scale_colour_dist(pos) +
    labs(title = title_ramp,
         x = x_lab_title,
         y = y_lab_title,
         col = legend_label)
  if (plot_st){
    max_wd = df_wd |> filter(tag == "ra") |> summarise(m = max(wd)) |> as.numeric()
    df_text = data.frame(time = 0.5* (head(st_sep_time_mod, -1) + tail(st_sep_time_mod, -1)),
                         height = rep(0.8 * max_wd, length(st_labels_en)),
                         label = st_labels_en)
    p1 = p1 +
      geom_vline(xintercept = head(tail(st_sep_time_mod, -1),-1),
                 linetype = "dashed",
                 color = "black",
                 lwd = 0.5) +
      geom_text(data = df_text,
                aes(x = time,
                    y = height,
                    label = label),
                inherit.aes = FALSE,
                size = st_text_size)
  }
  
  p2 = df_wd |>
    filter(tag == "pl") |>
    ggplot( aes(x = t, y = wd, color = dist)) + 
    geom_line() +
    scale_colour_dist(pos) +
    labs(title = title_platform,
         x = x_lab_title,
         y = y_lab_title,
         col = legend_label)
  if (plot_st){
    max_wd = df_wd |> filter(tag == "pl") |> summarise(m = max(wd)) |> as.numeric()
    
    df_text = data.frame(time = 0.5* (head(st_sep_time_mod, -1) + tail(st_sep_time_mod, -1)),
                         height = rep(0.8 * max_wd, length(st_sep_time_mod)-1),
                         label = st_labels_en)
    
    p2 = p2 +
      geom_vline(xintercept = head(tail(st_sep_time_mod, -1),-1),
                 linetype = "dashed",
                 color = "black",
                 lwd = 0.5) +
      geom_text(data = df_text,
                aes(x = time,
                    y = height,
                    label = label),
                inherit.aes = FALSE,
                size = st_text_size)
  }
  p3 = ggpubr::ggarrange(p2, p1, ncol = 2, nrow = 1, labels = LETTERS[1:2], font.label = pab_label_font, legend = "bottom", common.legend = TRUE)
  return(p3)
}

plot_sfig12 = function(){
  p = plot_wd_time_domain(pos = positions_examined)
  pab_save(p, fig = "S12", cols = 2, height = 10, dir = "figs/sm")
}
plot_sfig12()


#### Supp Figure 13: Extinction scenarios ####
plot_sfig13_extinction_scenarios_time = function(){
  y_limit = 1700
  names = c("t", "rate", "ext_scen")
  df = data.frame(matrix(nrow = 0, ncol = length(names)))
  for (ext_scenario in names(ext_scen)){
    f = ext_scen[[ext_scenario]]
    resc = ext_rate_rescaler_ext
    if (ext_scenario == "constant"){resc = ext_rate_rescaler_const}
    df2 = data.frame(t = t,
                     rate = f(t) * resc,
                     ext_scen = rep(ext_scenario, length(t)))
    df = rbind(df, df2)
  }
  df$ext_scen = factor(df$ext_scen)
  
  st_sep_time_mod = c(-0.2, st_sep_time, 4.2)
  df_text = data.frame(time = 0.5* (head(st_sep_time_mod, -1) + tail(st_sep_time_mod, -1)),
                       height = rep(y_limit, length(st_labels_en)),
                       label = st_labels_en)
  plot_list = list()
  titles = c("constant" = "Constant extinction rate",
             "TST" = "Extinction in TST",
             "HST" = "Extinction in HST",
             "RST" = "Extinction in RST",
             "LST" = "Extinction in LST")
  for (i in seq_along(ext_scen)){
    case = names(ext_scen)[i]
    p = df |>
      filter(ext_scen == case) |>
      ggplot(aes(x = t, y = rate, color = ext_scen)) +
      geom_line() +
      scale_colour_manual(values = scen_col) +
      labs(x = label_time_emt,
           y = label_ext_rate,
           title = titles[case]) +
      ylim( c(0,y_limit)) +
      geom_vline(xintercept = st_sep_time,
                 linetype = "dashed") +
      theme(legend.position = "none") +
      geom_text(data = df_text,
                aes(x = time,
                    y = height,
                    label = label),
                inherit.aes = FALSE,
                size = st_text_size)
    plot_list[[i]] = p
  }
  p = ggarrange(plotlist = plot_list,
                nrow = 3,
                ncol = 2,
                labels = LETTERS[1:5], font.label = pab_label_font)
  pab_save(p, fig = "S13", cols = 2, height = 20, dir = "figs/sm")
}
plot_sfig13_extinction_scenarios_time()



#### Supp Figure 14 and 15: Signor lipps effect in ramp and platform ####

plot_sfig14 = function(seed){
  # plot signor-lipps effect for all positions in platform
  set.seed(seed)
  rates = rates_used
  pos = positions_examined
  case = "pl"
  pl_list = list()
  for (i in seq_along(pos)){
    pl_list[[i]] = plot_lo_by_rate(case = case,
                                   pos = pos[i],
                                   rates = rates,
                                   title = lo_title(case, pos[i], wrap = TRUE))
  }
  p = ggarrange( plotlist = pl_list, nrow = 3, ncol = 2,
                 labels = LETTERS[1:5], font.label = pab_label_font)
  pab_save(p, fig = "S14", cols = 2, height = 20, dir = "figs/sm")
}
plot_sfig14(seed = seed_supp + 13)

plot_sfig15= function(seed){
  # plot signor-lipps effect for all positions in ramp
  set.seed(seed)
  rates = rates_used
  pos = positions_examined
  case = "ra"
  pl_list = list()
  for (i in seq_along(pos)){
    pl_list[[i]] = plot_lo_by_rate(case = case,
                                   pos = pos[i],
                                   rates = rates,
                                   title = lo_title(case, pos[i], wrap = TRUE))
  }
  p = ggarrange( plotlist = pl_list, nrow = 3, ncol = 2,
                 labels = LETTERS[1:5], font.label = pab_label_font)
  pab_save(p, fig = "S15", cols = 2, height = 20, dir = "figs/sm")
}
plot_sfig15(seed = seed_supp + 14)

#### Supp Figures 16 and 17: Extinction scenarios ####
plot_sfig16 = function(seed){
  set.seed(seed)
  pos = positions_examined
  case = "pl"
  rate = systract_com_rate
  pl_list = list()
  for (i in seq_along(pos)){
    pl_list[[i]] = plot_ext_scenario_comparison(rate = rate,
                                                dist = pos[i],
                                                case = case,
                                                title = lo_title(case, pos[i], wrap = TRUE))
  }
  
  p = ggarrange(plotlist = pl_list, nrow = 3, ncol = 2,
                labels = LETTERS[1:5], font.label = pab_label_font)
  pab_save(p, fig = "S16", cols = 2, height = 20, dir = "figs/sm")
}
plot_sfig16(seed = seed_supp + 15)

plot_sfig17 = function(seed){
  set.seed(seed)
  pos = positions_examined
  case = "ra"
  rate = systract_com_rate
  pl_list = list()
  for (i in seq_along(pos)){
    pl_list[[i]] = plot_ext_scenario_comparison(rate = rate,
                                                dist = pos[i],
                                                case = case,
                                                title = lo_title(case, pos[i], wrap = TRUE))
  }
  
  p = ggarrange(plotlist = pl_list, nrow = 3, ncol = 2,
                labels = LETTERS[1:5], font.label = pab_label_font)
  pab_save(p, fig = "S17", cols = 2, height = 20, dir = "figs/sm")
}

plot_sfig17(seed = seed_supp + 16)

#### Supp Figures 18 and 19: Spatial correlations of extinction scenarios ####

plot_sfig18 = function(seed){
  set.seed(seed)
  rate = spat_comp_rate
  case = "pl"
  ext_scenario_names = names(ext_scen)
  pos = positions_examined
  titles = c("constant" = "Platform: Constant extinction rate",
             "HST" = "Platform: Extinction in HST",
             "RST" = "Platform: Extinction in RST",
             "LST" = "Platform: Extinction in LST",
             "TST" = "Platform: Extinction in TST")
  plot_list = list()
  for (i in seq_along(ext_scenario_names)){
    plot_list[[i]] = plot_spat_corr_ext(rate = rate,
                                        case = case,
                                        ext_sce = ext_scenario_names[i],
                                        pos = pos) +
      labs(title = titles[ext_scenario_names[i]])
  }
  p = ggarrange(plotlist = plot_list,
                ncol = 2,
                nrow = 3,
                labels = LETTERS[1:5], font.label = pab_label_font)
  pab_save(p, fig = "S18", cols = 2, height = 20, dir = "figs/sm")
  
}
plot_sfig18(seed = seed_supp + 17)

plot_sfig19 = function(seed){
  set.seed(seed)
  rate = spat_comp_rate
  case = "ra"
  ext_scenario_names = names(ext_scen)
  pos = positions_examined
  plot_list = list()
  titles = c("constant" = "Ramp: Constant extinction rate",
             "HST" = "Ramp: Extinction in HST",
             "RST" = "Ramp: Extinction in RST",
             "LST" = "Ramp: Extinction in LST",
             "TST" = "Ramp: Extinction in TST")
  for (i in seq_along(ext_scenario_names)){
    plot_list[[i]] = plot_spat_corr_ext(rate = rate,
                                        case = case,
                                        ext_sce = ext_scenario_names[i],
                                        pos = pos) +
      labs(title = titles[ext_scenario_names[i]])
  }
  p = ggarrange(plotlist = plot_list,
                ncol = 2,
                nrow = 3,
                labels = LETTERS[1:5], font.label = pab_label_font)
  pab_save(p, fig = "S19", cols = 2, height = 20, dir = "figs/sm")
  
}

plot_sfig19(seed = seed_supp + 18)



  #### Parameter scan: extinction scenario by rate ####

set.seed(seed_supp + 19)
plot_ext_scen_by_rate = function(rate, pos = c(3,10.5)){
  # compare ext scenarios at different locations
  p1 = plot_ext_scenario_comparison(rate = rate, 
                                    dist = pos[1],
                                    case = "ra",
                                    title = "Platform top")
  p2 = plot_ext_scenario_comparison(rate = rate, 
                                    dist = pos[2],
                                    case = "ra", title = "Platform distal slope")
  p3 = ggpubr::ggarrange(p1,p2, ncol = 2, nrow =1, common.legend = TRUE, legend = "bottom", labels = LETTERS[1:2])
  name = paste0("figs/lo_comp_different_ext_scenarios_rate_", rate, ".png")
  ggsave(filename = name,
         plot = p3)
}

for (rate in c(1,3,10,30,100,300,1000,3000)){
  plot_ext_scen_by_rate(rate = rate)
}


#### UNUSED FIGURE: comparison of extinction scenarios ####

plot_lo_comparison = function(){
  rates = rates_shortened
  p1 = plot_lo_by_rate(case = "pl",
                       pos = 3, 
                       rates = rates,
                       title = 'Platform top')
  p2 = plot_lo_by_rate(case = "pl",
                       pos = 10.5, 
                       rates = rates,
                       title = 'Platform ramp')
  p3 = ggpubr::ggarrange(p1, p2, ncol = 2, nrow = 1, labels = LETTERS[1:2], common.legend = TRUE, legend = "bottom") 
  return(p3)
}

plot_figUNKNOWN = function(seed){
  set.seed(seed)
  p = plot_lo_comparison()
  ggsave("figs/ms_unknown_fig_no.png", p)
}
plot_figUNKNOWN(seed = seed_supp + 20)

#### Figures: spatial comparison of extinction scenarios ####
set.seed(seed_supp + 21)
if (!dir.exists("figs/spat_comp/")){dir.create("figs/spat_comp/", recursive = TRUE)}
for (case in cases){
  for (ext_scenario in names(ext_scen)){
    for (rate in c(5,10,30)){
      p = plot_spat_corr_ext(rate = rate, 
                             case = case, 
                             ext_sce = ext_scenario,
                             pos = positions_examined)
      p
      ggsave(filename = paste0("figs/spat_comp/spat_comp_",case, "_", rate, "_", ext_scenario,".png"))
    }
  }
}

