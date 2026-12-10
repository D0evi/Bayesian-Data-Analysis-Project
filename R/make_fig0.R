.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(scales)
})

proj <- "."
prep <- readRDS(file.path(proj, "fits/prepared_data.rds"))
d <- prep$d_train

nc <- d |> count(nil, sort = TRUE) |> mutate(rank = row_number())
med_n    <- median(nc$n)
n_one    <- sum(nc$n == 1)
n_sparse <- sum(nc$n <= 5)
max_eur  <- max(d$price_eur)

theme_bda <- function(base_size = 10.2) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 0.9, hjust = 0, margin = margin(b = 3)),
      plot.subtitle = element_text(color = "#444444", size = base_size - 1.2, margin = margin(b = 7)),
      axis.title = element_text(face = "bold", size = base_size - 0.4),
      strip.text = element_text(face = "bold", size = base_size - 0.2),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = base_size - 0.5),
      plot.margin = margin(8, 12, 8, 8)
    )
}

# Panel A: Ranked NIL sample sizes (visible bars down to n = 1 on log10 scale)
nc_plot <- nc |>
  mutate(
    tier = case_when(
      n >= 100 ~ ">=100",
      n <= 5   ~ "<=5",
      TRUE     ~ "6-99"
    ),
    tier = factor(tier, levels = c(">=100", "6-99", "<=5"))
  )

hl_a <- tibble(
  rank = c(1, 5, nc$rank[nc$nil == "BOVISA"], 73),
  n    = c(245, 134, 26, 1),
  lbl  = c(
    "Duomo (n = 245)",
    "Brera (n = 134)",
    "Bovisa (n = 26)",
    sprintf("Figino, Trenno, ...\n(%d NILs with n = 1)", n_one)
  ),
  lx = c(12, 18, 43, 66),
  ly = c(245, 134, 52, 13),
  hj = c(0, 0, 0, 0.5)
)

p0a <- ggplot(nc_plot) +
  geom_rect(
    aes(xmin = rank - 0.40, xmax = rank + 0.40, ymin = 0.65, ymax = n, fill = tier),
    alpha = 0.92
  ) +
  geom_segment(
    data = hl_a,
    aes(x = ifelse(hj == 0, lx - 1.2, lx + 2), xend = rank, y = ifelse(hj == 0, ly, ly * 0.68), yend = n * 1.04),
    color = "#444444", linewidth = 0.35
  ) +
  geom_label(
    data = hl_a,
    aes(x = lx, y = ly, label = lbl, hjust = hj),
    size = 2.55, fontface = "bold",
    fill = alpha("white", 0.92), label.padding = unit(0.14, "lines"), linewidth = 0.2
  ) +
  scale_y_log10(breaks = c(1, 5, 20, 100, 250), labels = c("1", "5", "20", "100", "250")) +
  scale_x_continuous(breaks = c(1, 20, 40, 60, 76)) +
  scale_fill_manual(
    values = c(">=100" = "#08519c", "6-99" = "#6baed6", "<=5" = "#d95f02"),
    name = "NIL Size"
  ) +
  coord_cartesian(xlim = c(0.4, 77), ylim = c(0.68, 330)) +
  labs(
    title = "NIL Sample-Size Imbalance (76 Training NILs)",
    x = "Milan NIL Rank",
    y = "Listings"
  ) +
  theme_bda(10.0)

fig0 <- p0a
print(fig0)

fig_dir <- file.path(proj, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(fig_dir, "fig0_intro_challenges.pdf"), fig0, width = 6.2, height = 4.6, device = cairo_pdf)
ggsave(file.path(fig_dir, "fig0_intro_challenges.png"), fig0, width = 6.2, height = 4.6, dpi = 300, bg = "white")
cat("Saved fixed fig0_intro_challenges successfully!\n")

