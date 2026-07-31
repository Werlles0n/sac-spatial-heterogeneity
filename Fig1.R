# ==============================================================================
# FIGURE 1: Spatial Autocorrelation
# ==============================================================================

library(ggplot2)
library(patchwork)
library(dplyr)

# ── Palette ───────────────────────────────────────────────────────────────────
COL_NEG  <- "#2166AC"   # blue  — low values
COL_MID  <- "#F7F7F7"   # white — mean / zero
COL_POS  <- "#D6604D"   # orange-red — high values
COL_LINE <- "#111111"   # near-black OLS line

N <- 12

# ── Field simulator ───────────────────────────────────────────────────────────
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
  v   <- sm[cbind(g$x, g$y)]
  g$z <- as.numeric(scale(v))
  g
}

# ── Data ──────────────────────────────────────────────────────────────────────
s <- 2
g_pos  <- sim_continuous(N, seed = s, radius = 3)

g_none <- sim_continuous(N, seed = s, radius = 0)

g_neg_base <- sim_continuous(N, seed = s, radius = 3)
g_neg <- g_neg_base |>
  mutate(
    z = z * ifelse((x + y) %% 2 == 0, 1, -1),
    z = as.numeric(scale(z))
  )

# ── Rook spatial lag ──────────────────────────────────────────────────────────
compute_rook_lag <- function(values, n) {
  lag <- numeric(length(values))
  for (k in seq_along(values)) {
    xi  <- (k - 1L) %%  n + 1L
    yi  <- (k - 1L) %/% n + 1L
    idx <- integer(0)
    if (xi > 1L) idx <- c(idx, (yi - 1L) * n + (xi - 1L))
    if (xi < n)  idx <- c(idx, (yi - 1L) * n + (xi + 1L))
    if (yi > 1L) idx <- c(idx, (yi - 2L) * n +  xi)
    if (yi < n)  idx <- c(idx,  yi       * n +  xi)
    lag[k] <- mean(values[idx])
  }
  lag
}

compute_moran <- function(df, n) {
  z  <- df$z
  wz <- compute_rook_lag(z, n)
  I  <- sum(z * wz) / sum(z ^ 2)
  list(z = z, wz = wz, I = round(I, 3))
}

m_pos  <- compute_moran(g_pos,  N)
m_none <- compute_moran(g_none, N)
m_neg  <- compute_moran(g_neg,  N)

# ── GLOBAL axis limit ─────────────────────────────────────────────────────────
global_lim <- max(
  abs(c(m_pos$z,  m_pos$wz)),
  abs(c(m_none$z, m_none$wz)),
  abs(c(m_neg$z,  m_neg$wz))
) * 1.12

# ── Themes ────────────────────────────────────────────────────────────────────
BASE_TILE  <- 10
BASE_MORAN <- 10

theme_tile <- function() {
  theme_minimal(base_size = BASE_TILE) +
    theme(
      axis.title       = element_blank(),
      axis.text        = element_blank(),
      axis.ticks       = element_blank(),
      panel.grid       = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      panel.border     = element_rect(color = "grey50", fill = NA, linewidth = 0.40),
      legend.position  = "none",
      plot.subtitle    = element_text(size = 10, hjust = 0.5, color = "grey15", face = "bold", margin = margin(b = 1, t = 0)),
      plot.tag         = element_text(face = "bold", size = 13),
      plot.tag.position = c(0.02, 0.8),
      plot.margin      = margin(t = 12, r = 4, b = 4, l = 6) 
    )
}

theme_moran <- function() {
  theme_minimal(base_size = BASE_MORAN) +
    theme(
      panel.grid.major  = element_line(color = "grey92", linewidth = 0.25),
      panel.grid.minor  = element_blank(),
      panel.background  = element_rect(fill = "white", color = NA),
      panel.border      = element_rect(color = "grey50", fill = NA, linewidth = 0.40),
      axis.title        = element_text(size = 9, color = "grey25", face = "italic"),
      axis.text         = element_text(size = 8, color = "grey35"),
      axis.ticks        = element_line(color = "grey55", linewidth = 0.25),
      axis.ticks.length = unit(3, "pt"),
      plot.subtitle     = element_text(face = "bold", size = 10, hjust = 0.5, color = "grey15", margin = margin(b = 1, t = 0)),
      plot.tag          = element_text(face = "bold", size = 13),
      plot.tag.position = c(0.02, 0.87), 
      plot.margin       = margin(t = 12, r = 4, b = 4, l = 6)
    )
}

# ── Panel constructors ────────────────────────────────────────────────────────

make_tile <- function(df, subtitle = "", tag = "") {
  zmax <- max(abs(df$z))
  ggplot(df, aes(x = x, y = y, fill = z)) +
    geom_tile(color = "white", linewidth = 0.15) +
    scale_fill_gradient2(
      low      = COL_NEG,
      mid      = COL_MID,
      high     = COL_POS,
      midpoint = 0,
      limits   = c(-zmax, zmax),
      guide    = "none"
    ) +
    coord_equal(expand = FALSE) +
    labs(subtitle = subtitle, tag = tag) +
    theme_tile()
}

make_moran_plot <- function(moran_obj, lim, tag = "") {
  df <- data.frame(z = moran_obj$z, wz = moran_obj$wz)
  I  <- moran_obj$I
  
  ql <- data.frame(
    x     = c(-lim * 0.70,  lim * 0.70,  lim * 0.70, -lim * 0.70),
    y     = c(-lim * 0.84, -lim * 0.84,  lim * 0.84,  lim * 0.84),
    label = c("LL",         "HL",         "HH",        "LH")
  )
  
  title_label <- paste0("I = ", I)
  
  ggplot(df, aes(x = z, y = wz)) +
    annotate("rect", xmin = 0, xmax =  lim, ymin = 0, ymax =  lim, fill = "#D6604D", alpha = 0.08) +
    annotate("rect", xmin = -lim, xmax = 0, ymin = -lim, ymax = 0, fill = "#2166AC", alpha = 0.08) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey65", linewidth = 0.35) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey65", linewidth = 0.35) +
    geom_point(aes(color = z), size = 1.6, alpha = 0.82, shape = 16) +
    scale_color_gradient2(low = COL_NEG, mid = COL_MID, high = COL_POS, midpoint = 0, guide = "none") +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = COL_LINE, linewidth = 1.0) +
    geom_text(data = ql, aes(x = x, y = y, label = label), size = 3.2, color = "grey55", fontface = "plain", inherit.aes = FALSE) +
    scale_x_continuous(limits = c(-lim, lim), breaks = scales::pretty_breaks(n = 4)) +
    scale_y_continuous(limits = c(-lim, lim), breaks = scales::pretty_breaks(n = 4)) +
    coord_fixed(ratio = 1, xlim  = c(-lim, lim), ylim  = c(-lim, lim), expand = FALSE) +
    labs(subtitle = title_label, 
         x = expression(italic(z)[italic(i)]), 
         y = expression(italic(W) * italic(z)[italic(i)]), 
         tag = tag) +
    theme_moran()
}

# ── Build panels
tile_pos  <- make_tile(g_pos,  "Positive", tag = "a)")
tile_none <- make_tile(g_none, "Complete spatial\nrandomness", tag = "b)")
tile_neg  <- make_tile(g_neg,  "Negative", tag = "c)")

moran_pos <- make_moran_plot(m_pos,  global_lim, tag = "d)")
moran_none<- make_moran_plot(m_none, global_lim, tag = "e)")
moran_neg <- make_moran_plot(m_neg,  global_lim, tag = "f)")

# ── Row and column labels ─────────────────────────────────────────────────────
make_row_label <- function(label) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5,
             label    = label,
             fontface = "bold",
             size     = 4.5,
             hjust    = 0.5,
             vjust    = 0.5,
             color    = "grey12",
             angle    = 90) +
    theme_void() +
    theme(plot.margin = margin(r = 0, l = 0))
}

lbl_tile  <- make_row_label("Spatial field")
lbl_moran <- make_row_label("Moran scatterplot")

# ── Layout:
layout <- c(
  area(1, 1), area(1, 2), area(1, 3), area(1, 4), 
  area(2, 1), area(2, 2), area(2, 3), area(2, 4)  
)

fig1a <- wrap_plots(
  lbl_tile,  tile_pos,  tile_none,  tile_neg,
  lbl_moran, moran_pos, moran_none, moran_neg,
  design = layout
) +
  plot_layout(
    widths  = c(0.25, 1, 1, 1),
    heights = c(1, 1)
  ) +
  plot_annotation(theme = theme(
    plot.margin  = margin(t = 2, r = 4, b = 2, l = 2)
  ))

print(fig1a)

# ── Export ────────────────────────────────────────────────────────────────────
ggsave("fig_sac_moran.pdf",
       plot        = fig1a,
       width       = 183,
       height      = 135,
       units       = "mm",
       useDingbats = FALSE)

ggsave("fig_sac_moran.png",
       plot        = fig1a,
       width       = 183,
       height      = 135,
       units       = "mm",
       dpi         = 300,
       bg          = "white")
