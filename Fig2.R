# ==============================================================================
# FIGURE 2: Three regimes of the spatial stochastic process
# ==============================================================================

library(ggplot2)
library(patchwork)
library(dplyr)

# ── Palette ───────────────────────────────────────────────────────────────────
COL_NEG  <- "#2166AC"
COL_MID  <- "#F7F7F7"
COL_POS  <- "#D6604D"
N        <- 16
WIN_RAD  <- 2 

# ── Simulator ─────────────────────────────────────────────────────────────────
sim_continuous <- function(n, seed, radius = 2) {
  set.seed(seed)
  raw <- matrix(rnorm(n ^ 2), nrow = n, ncol = n)
  sm  <- matrix(0,            nrow = n, ncol = n)
  for (xi in seq_len(n))
    for (yi in seq_len(n)) {
      xr <- max(1, xi - radius):min(n, xi + radius)
      yr <- max(1, yi - radius):min(n, yi + radius)
      sm[xi, yi] <- mean(raw[xr, yr])
    }
  g   <- expand.grid(x = seq_len(n), y = seq_len(n))
  g$z <- as.numeric(scale(sm[cbind(g$x, g$y)]))
  g
}

# ── Diagnostics ───────────────────────────────────────────────────────────────
compute_local_mean <- function(df, n, r = WIN_RAD) {
  mat <- matrix(df$z, nrow = n, ncol = n)
  out <- matrix(0,    nrow = n, ncol = n)
  for (xi in seq_len(n))
    for (yi in seq_len(n)) {
      xr <- max(1, xi - r):min(n, xi + r)
      yr <- max(1, yi - r):min(n, yi + r)
      out[xi, yi] <- mean(mat[xr, yr])
    }
  df$lstat <- out[cbind(df$x, df$y)]
  df
}

compute_local_var <- function(df, n, r = WIN_RAD) {
  mat <- matrix(df$z, nrow = n, ncol = n)
  out <- matrix(0,    nrow = n, ncol = n)
  for (xi in seq_len(n))
    for (yi in seq_len(n)) {
      xr   <- max(1, xi - r):min(n, xi + r)
      yr   <- max(1, yi - r):min(n, yi + r)
      vals <- mat[xr, yr]
      out[xi, yi] <- if (length(vals) > 1) var(as.vector(vals)) else 0
    }
  df$lstat <- out[cbind(df$x, df$y)]
  df
}

# ── Data ──────────────────────────────────────────────────────────────────────

# Row 1 — stationary
g_stat <- sim_continuous(N, seed = 55, radius = 2)

# Row 2 — trend in X only: grad = (x-1)/(N-1)
# Gradient in x only ensures that the transect at constant y = N/2
# captures all the variation, making the OLS line clearly sloped
g_trend <- sim_continuous(N, seed = 77, radius = 2) |>
  mutate(
    grad = (x - 1) / (N - 1),          # 0 (x=1) → 1 (x=N), constant y
    z    = as.numeric(scale(z + 2.0 * grad))
  )

# Row 3 — structural break in covariance
g_coarse <- sim_continuous(N, seed = 31, radius = 3)
g_fine   <- sim_continuous(N, seed = 83, radius = 1)
g_struct <- bind_rows(
  filter(g_coarse, x <= N / 2),
  filter(g_fine,   x >  N / 2)
) |> arrange(x, y) |> mutate(z = as.numeric(scale(z)))

# Diagnostics
d_stat_lv   <- compute_local_var(g_stat,   N)
d_trend_lm  <- compute_local_mean(g_trend, N)
d_struct_lv <- compute_local_var(g_struct, N)

# Shared scales
global_var_lim <- max(max(d_stat_lv$lstat), max(d_struct_lv$lstat))

# Global Y-axis limit for transects: fair amplitude comparison
global_z_lim <- max(
  max(abs(g_stat$z)),
  max(abs(g_trend$z)),
  max(abs(g_struct$z))
) * 1.15

# ── Theme ─────────────────────────────────────────────────────────────────────
BASE <- 9

theme_tile <- function() {
  theme_minimal(base_size = BASE) +
    theme(
      axis.title = element_blank(), axis.text = element_blank(),
      axis.ticks = element_blank(), panel.grid = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      panel.border     = element_rect(color = "grey50", fill = NA, linewidth = 0.40),
      legend.position  = "none",
      plot.subtitle    = element_text(size = 8, hjust = 0.5, color = "grey15",
                                      face = "bold", margin = margin(b = 1, t = 0)),
      plot.tag          = element_text(face = "bold", size = 12),
      plot.tag.position = c(-0.10, 0.88),
      plot.margin       = margin(t = 10, r = 8, b = 2, l = 18)
    )
}

theme_transect <- function() {
  theme_minimal(base_size = BASE) +
    theme(
      axis.title.x  = element_blank(),
      axis.text.x   = element_blank(),
      axis.ticks.x  = element_blank(),
      axis.title.y  = element_text(size = 7.5, color = "grey30", face = "italic",
                                   angle = 90, vjust = 0.5),
      axis.text.y   = element_text(size = 7, color = "grey40"),
      axis.ticks.y  = element_line(color = "grey55", linewidth = 0.2),
      panel.grid.major.y = element_line(color = "grey93", linewidth = 0.2),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      panel.border     = element_rect(color = "grey50", fill = NA, linewidth = 0.40),
      legend.position  = "none",
      plot.subtitle    = element_text(size = 7.5, hjust = 0.5, color = "grey40",
                                      face = "italic", margin = margin(b = 1, t = 0)),
      plot.tag          = element_text(face = "bold", size = 12),
      plot.tag.position = c(0.01, 0.88),
      plot.margin       = margin(t = 10, r = 8, b = 2, l = 4)
    )
}

theme_diag <- function() {
  theme_minimal(base_size = BASE) +
    theme(
      axis.title = element_blank(), axis.text = element_blank(),
      axis.ticks = element_blank(), panel.grid = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      panel.border     = element_rect(color = "grey50", fill = NA, linewidth = 0.40),
      legend.position  = "none",
      plot.subtitle    = element_text(size = 7.5, hjust = 0.5, color = "grey40",
                                      face = "italic", margin = margin(b = 1, t = 0)),
      plot.tag          = element_text(face = "bold", size = 12),
      plot.tag.position = c(-0.10, 0.88),
      plot.margin       = margin(t = 10, r = 8, b = 2, l = 18)
    )
}

# ── Constructors ──────────────────────────────────────────────────────────────
make_tile <- function(df, subtitle = "", tag = "") {
  zmax <- max(abs(df$z))
  ggplot(df, aes(x = x, y = y, fill = z)) +
    geom_tile(color = "white", linewidth = 0.12) +
    scale_fill_gradient2(low = COL_NEG, mid = COL_MID, high = COL_POS,
                         midpoint = 0, limits = c(-zmax, zmax), guide = "none") +
    coord_equal(expand = FALSE) +
    labs(subtitle = subtitle, tag = tag) +
    theme_tile()
}

# zlim passed externally → global Y-axis, comparable across all 3 transects
make_transect <- function(df, subtitle = "", tag = "", zlim,
                          add_trend = FALSE, add_break = FALSE) {
  df_1d <- filter(df, y == round(N / 2))
  
  p <- ggplot(df_1d, aes(x = x, y = z)) +
    geom_hline(yintercept = 0, linetype = "dashed",
               color = "grey60", linewidth = 0.35) +
    geom_line(color = "grey25", linewidth = 0.7) +
    geom_point(aes(color = z), size = 2.2, shape = 16) +
    scale_color_gradient2(low = COL_NEG, mid = COL_MID, high = COL_POS,
                          midpoint = 0, guide = "none") +
    scale_x_continuous(limits = c(0.5, N + 0.5), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-zlim, zlim), breaks = c(-2, 0, 2)) +
    labs(subtitle = subtitle, tag = tag, y = "z") +
    theme_transect()
  
  if (add_trend)
    p <- p + geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                         color = "#B22222", linewidth = 0.9, linetype = "dotted")
  
  if (add_break)
    p <- p + geom_vline(xintercept = N / 2 + 0.5,
                        color = "grey25", linewidth = 0.7, linetype = "dashed")
  p
}

make_var_map <- function(df, subtitle = "", tag = "", lim = NULL) {
  if (is.null(lim)) lim <- max(df$lstat)
  ggplot(df, aes(x = x, y = y, fill = lstat)) +
    geom_tile(color = "white", linewidth = 0.12) +
    scale_fill_gradient(low = "#FFF5EB", high = "#7F2704",
                        limits = c(0, lim), guide = "none") +
    coord_equal(expand = FALSE) +
    labs(subtitle = subtitle, tag = tag) +
    theme_diag()
}

make_mean_map <- function(df, subtitle = "", tag = "") {
  lmax <- max(abs(df$lstat))
  ggplot(df, aes(x = x, y = y, fill = lstat)) +
    geom_tile(color = "white", linewidth = 0.12) +
    scale_fill_gradient2(low = COL_NEG, mid = COL_MID, high = COL_POS,
                         midpoint = 0, limits = c(-lmax, lmax), guide = "none") +
    coord_equal(expand = FALSE) +
    labs(subtitle = subtitle, tag = tag) +
    theme_diag()
}

make_row_label <- function(label) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = label,
             fontface = "bold", size = 3.8, hjust = 0.5, vjust = 0.5,
             color = "grey12", angle = 90) +
    theme_void() + theme(plot.margin = margin(r = 0, l = 0))
}

make_col_header <- function(label) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = label,
             fontface = "bold", size = 3.6, hjust = 0.5, vjust = 0.5,
             color = "grey12") +
    theme_void() + theme(plot.margin = margin(b = 0, t = 2))
}

# ── Panels — reading by ROW ───────────────────────────────────────────────────
# a, b, c = stationary
# d, e, f = trend (1st order)
# g, h, i = structural break (2nd order)

lbl_stat   <- make_row_label("Stationary")
lbl_trend  <- make_row_label("1st-order\nnon-stationarity")
lbl_struct <- make_row_label("2nd-order\nnon-stationarity")

hdr_field    <- make_col_header("Spatial field")
hdr_transect <- make_col_header("Cross-section (y = N/2)")
hdr_diag     <- make_col_header("Diagnostic")

# Row 1 — stationary: a, b, c
map_stat  <- make_tile(g_stat, "Stationary", tag = "a)")
tr_stat   <- make_transect(g_stat,
                           subtitle = "Stable fluctuation around \u03bc = 0",
                           tag = "b)", zlim = global_z_lim)
diag_stat <- make_var_map(d_stat_lv,
                          subtitle = "Var[Z(s)] — uniform",
                          tag = "c)", lim = global_var_lim)

# Row 2 — trend: d, e, f
map_trend  <- make_tile(g_trend, "Trend", tag = "d)")
tr_trend   <- make_transect(g_trend,
                            subtitle = "Rising mean (OLS trend in red)",
                            tag = "e)", zlim = global_z_lim, add_trend = TRUE)
diag_trend <- make_mean_map(d_trend_lm,
                            subtitle = "E[Z(s)] — gradient visible",
                            tag = "f)")

# Row 3 — structural break: g, h, i
map_struct <- make_tile(g_struct, "Structural break", tag = "g)") +
  geom_vline(xintercept = N / 2 + 0.5,
             color = "grey25", linewidth = 0.7, linetype = "dashed")

tr_struct <- make_transect(g_struct,
                           subtitle = "Amplitude increases after break",
                           tag = "h)", zlim = global_z_lim, add_break = TRUE)

# Annotations in WHITE and larger size for contrast against warm background
diag_struct <- make_var_map(d_struct_lv,
                            subtitle = "Var[Z(s)] — left low, right high",
                            tag = "i)", lim = global_var_lim) +
  geom_vline(xintercept = N / 2 + 0.5,
             color = "white", linewidth = 0.8, linetype = "dashed") +
  annotate("text", x = N / 4,     y = N * 0.87,
           label = "Low Var.", size = 3.2, color = "white",
           fontface = "bold") +
  annotate("text", x = 3 * N / 4, y = N * 0.87,
           label = "High Var.", size = 3.2, color = "white",
           fontface = "bold")

# ── Layout ────────────────────────────────────────────────────────────────────
layout <- c(
  area(1, 2), area(1, 3), area(1, 4),              # headers
  area(2, 1), area(2, 2), area(2, 3), area(2, 4),  # row 1
  area(3, 1), area(3, 2), area(3, 3), area(3, 4),  # row 2
  area(4, 1), area(4, 2), area(4, 3), area(4, 4)   # row 3
)

fig_combined <- wrap_plots(
  hdr_field, hdr_transect, hdr_diag,
  lbl_stat,   map_stat,   tr_stat,   diag_stat,
  lbl_trend,  map_trend,  tr_trend,  diag_trend,
  lbl_struct, map_struct, tr_struct, diag_struct,
  design = layout
) +
  plot_layout(
    widths  = c(0.22, 1, 1.15, 1),
    heights = c(0.07, 1, 1, 1)
  )

print(fig_combined)

# ── Export ────────────────────────────────────────────────────────────────────
ggsave("fig_stationarity_combined.pdf",
       plot = fig_combined, width = 183, height = 180,
       units = "mm", useDingbats = FALSE)

ggsave("fig_stationarity_combined.png",
       plot = fig_combined, width = 183, height = 180,
       units = "mm", dpi = 300, bg = "white")