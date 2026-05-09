#### About this script ####
## Title: Figure 5 – Birthweight percentile by placental PCR status
##
## Author: Liliana Fernandez-Urrutia, Javier Mancilla-Galindo
## ORCiD (LFU): https://orcid.org/0009-0001-9252-2636
## ORCiD (JMG): https://orcid.org/0000-0002-0718-467X
##
## Purpose: Fits a fractional logit regression model (quasibinomial family,
##          logit link) for birthweight percentile as a function of placental
##          PCR status, and produces Figure 5: individual observations with a
##          density violin overlay, and model-predicted means with 95%
##          confidence intervals displayed as white diamonds.
##          The figure is saved to results/output_figures/ and a copy is
##          placed in docs/manuscript/images/ for direct use in the manuscript.
##
## Note: This script is sourced into Leish_Placenta_Analysis.qmd, after
##       load_data.R has been sourced. It relies on packages and directories
##       already loaded/created by load_data.R.

#### START ####

# ── Fractional logit model ────────────────────────────────────────────────────

frac_data <- data_leishmania |>
  filter(!is.na(weight_percentile_frac), !is.na(pcr_bin))

fractional_model <- glm(
  weight_percentile_frac ~ pcr_bin,
  data   = frac_data,
  family = quasibinomial(link = "logit")
)

# ── Model predictions (response scale, converted to %) ───────────────────────

newdat    <- data.frame(pcr_bin = c(0L, 1L))
pred_link <- predict(fractional_model, newdata = newdat,
                     type = "link", se.fit = TRUE)

inv_logit <- function(z) 1 / (1 + exp(-z))
z_crit    <- qnorm(0.975)

pred_df <- tibble(
  pcr_grp = factor(
    c("PCR negative", "PCR positive"),
    levels = c("PCR negative", "PCR positive")
  ),
  fit = inv_logit(pred_link$fit)                               * 100,
  lo  = inv_logit(pred_link$fit - z_crit * pred_link$se.fit)  * 100,
  hi  = inv_logit(pred_link$fit + z_crit * pred_link$se.fit)  * 100
)

# ── Effect estimates (for inline reporting in .qmd) ───────────────────────────

coef_est <- coef(summary(fractional_model))["pcr_bin", "Estimate"]
se_est   <- coef(summary(fractional_model))["pcr_bin", "Std. Error"]
p_est    <- coef(summary(fractional_model))["pcr_bin", "Pr(>|t|)"]

frac_results <- list(
  or   = round(exp(coef_est),                       2),
  lo   = round(exp(coef_est - z_crit * se_est),     2),
  hi   = round(exp(coef_est + z_crit * se_est),     2),
  p    = ifelse(p_est < 0.001, "<0.001", sprintf("%.2f", p_est)),
  pred = pred_df
)

# ── Delta method CI for the absolute difference in predicted percentages ───────
#
# D = f(η₀) − f(η₁),  where f(η) = inv_logit(η) × 100
# ∂D/∂β₀ = f'(η₀) − f'(η₁)
# ∂D/∂β₁ =          −f'(η₁)
# f'(η)  = inv_logit(η) × (1 − inv_logit(η)) × 100

diff_fit <- frac_results$pred$fit[1] - frac_results$pred$fit[2]   # neg minus pos

V      <- vcov(fractional_model)         # 2×2 covariance matrix [β₀, β₁]
eta0   <- pred_link$fit[1]               # link-scale prediction, pcr_bin = 0
eta1   <- pred_link$fit[2]               # link-scale prediction, pcr_bin = 1

d_inv  <- function(eta) inv_logit(eta) * (1 - inv_logit(eta)) * 100

grad   <- c(d_inv(eta0) - d_inv(eta1),   # ∂D/∂β₀
            -d_inv(eta1))                 # ∂D/∂β₁

se_D     <- sqrt(as.numeric(t(grad) %*% V %*% grad))
diff_fit <- pred_df$fit[1] - pred_df$fit[2]
diff_lo  <- diff_fit - z_crit * se_D
diff_hi  <- diff_fit + z_crit * se_D

# ── Plotting data ─────────────────────────────────────────────────────────────

n_labels <- frac_data |>
  count(pcr_grp) |>
  mutate(pcr_lab = paste0(pcr_grp, "\n(n = ", n, ")"))

plot_data <- frac_data |>
  left_join(n_labels |> select(pcr_grp, pcr_lab), by = "pcr_grp")

pred_plot <- pred_df |>
  left_join(n_labels |> select(pcr_grp, pcr_lab), by = "pcr_grp")

palette_okabe <- c(
  "PCR negative" = "#0072B2",
  "PCR positive" = "#D55E00"
)

# ── Figure ────────────────────────────────────────────────────────────────────

fig5 <- ggplot(
  plot_data,
  aes(x = pcr_lab, y = weight_percentile, fill = pcr_grp, colour = pcr_grp)
) +
  geom_violin(trim = FALSE, alpha = 0.20, colour = NA, width = 0.80) +
  geom_quasirandom(width = 0.15, alpha = 0.65, size = 2, show.legend = FALSE) +
  geom_errorbar(
    data        = pred_plot,
    aes(x = pcr_lab, ymin = lo, ymax = hi),
    inherit.aes = FALSE,
    width       = 0.10,
    linewidth   = 1.1,
    colour      = "black"
  ) +
  geom_point(
    data        = pred_plot,
    aes(x = pcr_lab, y = fit),
    inherit.aes = FALSE,
    shape = 23, size = 4.5, stroke = 0.9,
    fill  = "white", colour = "black"
  ) +
  scale_fill_manual(values   = palette_okabe) +
  scale_colour_manual(values = palette_okabe) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, by = 20),
    name   = "Birthweight percentile"
  ) +
  scale_x_discrete(name = NULL) +
  theme_classic(base_size = 13) +
  theme(
    legend.position    = "none",
    axis.title.y       = element_text(face = "bold"),
    panel.grid.major.y = element_line(colour = "grey90"),
    panel.grid.minor   = element_blank()
  )

# ── Save ──────────────────────────────────────────────────────────────────────

fig5_file <- "Figure_5.png"

ggsave(
  filename = fig5_file,
  plot     = fig5,
  path     = figfolder,
  width    = 7,
  height   = 5.5,
  dpi      = 300,
  bg       = "white"
)

file.copy(
  from      = file.path(figfolder, fig5_file),
  to        = file.path(imgfolder, fig5_file),
  overwrite = TRUE
)

message("Figure 5 saved to ", figfolder, " and ", imgfolder)

saveRDS(
  list(frac_results = frac_results,
       diff_fit = diff_fit, diff_lo = diff_lo, diff_hi = diff_hi),
  here("results", "output_tables", "frac_results.rds")
)

# ── Submission-ready TIFF (PLOS NTD: LZW compression, double-column width) ──
ggsave(
  filename    = file.path(imgfolder, "Figure_5.tif"),   # PLOS naming convention
  plot        = fig5,
  device      = grDevices::tiff,
  width       = 7,       # keep your designed width (≤ 7.5" double-column max)
  height      = 5.5,
  dpi         = 300,
  bg          = "white",
  compression = "lzw"
)

# ── EPS (recommended by PLOS for R/RStudio outputs) ──
ggsave(
  filename = file.path(imgfolder, "Figure_5.eps"),
  plot     = fig5,
  device   = grDevices::cairo_ps,
  width    = 7,
  height   = 5.5,
  bg       = "white"
)

message("Figure 5 also saved as TIFF and EPS to ", imgfolder)

#### END OF SCRIPT ####
