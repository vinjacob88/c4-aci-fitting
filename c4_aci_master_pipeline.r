################################################################################
# C4 A/Ci Curve Fitting — Master Pipeline
# =========================================
# All 8 fitting methods + temperature response + diagnostic plots in one script.
#
# Methods:
#   1. PhotoGEA Rubisco-limited  (Vcmax + Vpmax + RL)
#   2. PhotoGEA ET-limited       (J + Vpmax + RL)
#   3. PhotoGEA Low-Ci           (Vpmax + RL from Ci ≤ 100)
#   4. PhotoGEA Hyperbola        (non-rectangular hyperbola)
#   5. Custom Zhou et al. 2019   (5-param joint cost: Vcmax, J, Vpmax, Rd, gm)
#   6. Belinda / plantecophys    (segmented NLS via AciC4)
#   7. C4Estimation package Zhou (C4EstimateWithoutCA)
#   8. Yuzhen pipeline           (low-Ci Vpmax + NRH for Amax)
#
# Outputs:
#   CSVs  — per-curve params for each method, best params, accession means,
#            temperature response fits, Topt/Tmin/Tmax/Tbreadth, initial slopes
#   Plots — method comparison boxplots, temp response curves, example fits,
#            Topt/Tbreadth bars, multi-panel accession summary
#
# Requirements:
#   install.packages(c("PhotoGEA", "plantecophys", "minpack.lm", "dplyr",
#                      "tidyr", "ggplot2", "gridExtra"))
#   devtools::install_github("zhouhaoran06/C4Estimation")
#
# Usage:
#   1. Set `DATA_FILE` and `OUT_DIR` below.
#   2. Source this script: source("c4_aci_master_pipeline.R")
################################################################################

# ═══════════════════════════════════════════════════════════════════════════════
# USER SETTINGS — EDIT THESE
# ═══════════════════════════════════════════════════════════════════════════════

DATA_FILE <- "aci_temp_response_master.csv"   # path to your raw A/Ci data
OUT_DIR   <- "output"                          # folder for all CSVs and PNGs

# ═══════════════════════════════════════════════════════════════════════════════
# SETUP
# ═══════════════════════════════════════════════════════════════════════════════

suppressPackageStartupMessages({
  library(PhotoGEA)
  library(plantecophys)
  library(C4Estimation)
  library(minpack.lm)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(gridExtra)
})

if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)
outpath <- function(f) file.path(OUT_DIR, f)

cat("PhotoGEA",       as.character(packageVersion("PhotoGEA")), "\n")
cat("plantecophys",   as.character(packageVersion("plantecophys")), "\n")
cat("C4Estimation loaded\n\n")

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — LOAD AND PREPARE DATA
# ═══════════════════════════════════════════════════════════════════════════════

d <- read.csv(DATA_FILE, stringsAsFactors = FALSE)
d$accession <- sub("^(.*)-[a-z]$", "\\1", d$Plant_ID)
d$A   <- d$Photo
d$Qin <- d$LeafQ.Qin
d$Pa  <- d$Meas.Pa

curve_ids <- unique(d$Curve_ID)
cat("Data loaded:", nrow(d), "rows,", length(curve_ids), "curves\n\n")

# PhotoGEA exdf object ---
pgd <- data.frame(
  A               = d$Photo,
  Ci              = d$Ci,
  Ca              = d$GasEx.Ca,
  Qin             = d$LeafQ.Qin,
  TleafCnd        = d$Tleaf,
  Pa              = d$Meas.Pa,
  DeltaPcham      = d$Meas.DeltaPcham,
  Oxygen          = 21,
  curve_identifier = d$Curve_ID,
  Plant_ID        = d$Plant_ID,
  Temp            = d$Temp_Numeric,
  accession       = d$accession,
  stringsAsFactors = FALSE
)

units_df <- data.frame(
  A = "micromol m^(-2) s^(-1)", Ci = "micromol mol^(-1)",
  Ca = "micromol mol^(-1)", Qin = "micromol m^(-2) s^(-1)",
  TleafCnd = "degrees C", Pa = "kPa", DeltaPcham = "kPa",
  Oxygen = "percent", curve_identifier = "", Plant_ID = "",
  Temp = "degrees C", accession = "",
  stringsAsFactors = FALSE
)
categories_df <- data.frame(
  A = "GasEx", Ci = "GasEx", Ca = "GasEx", Qin = "LeafQ",
  TleafCnd = "GasEx", Pa = "Meas", DeltaPcham = "Meas",
  Oxygen = "Const", curve_identifier = "user", Plant_ID = "user",
  Temp = "user", accession = "user",
  stringsAsFactors = FALSE
)
gasex_data <- exdf(pgd, units_df, categories_df)
gasex_data <- calculate_temperature_response(gasex_data, c4_temperature_param_vc, "TleafCnd")
gasex_data <- calculate_total_pressure(gasex_data, "Pa", "DeltaPcham")

cat("exdf prepared with", ncol(gasex_data), "columns\n\n")

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — HELPER FUNCTIONS
# ═══════════════════════════════════════════════════════════════════════════════

# --- 2a. Curve metadata from Curve_ID ---
parse_curve <- function(cid) {
  parts    <- strsplit(cid, "_")[[1]]
  plant_id <- parts[1]
  temp_num <- as.numeric(gsub("[^0-9]", "", parts[2]))
  acc      <- sub("-[a-z]$", "", plant_id)
  data.frame(Curve_ID = cid, Plant_ID = plant_id,
             Temp = temp_num, accession = acc, stringsAsFactors = FALSE)
}

# --- 2b. Custom Zhou 2019 joint cost function ---
R_gas <- 8.314e-3
arrhenius        <- function(v25, Ea, Tc)       v25 * exp(Ea * (Tc + 273.15 - 298.15) / (298.15 * R_gas * (Tc + 273.15)))
peaked_arrhenius <- function(v25, Ea, Ed, dS, Tc) {
  Tk <- Tc + 273.15
  num    <- v25 * exp(Ea * (Tk - 298.15) / (298.15 * R_gas * Tk))
  denom1 <- 1 + exp((298.15 * dS - Ed) / (298.15 * R_gas))
  denom2 <- 1 + exp((Tk * dS - Ed) / (R_gas * Tk))
  num * denom1 / denom2
}
calc_kinetics <- function(Tc) {
  list(
    Kc = arrhenius(650, 59.36, Tc),
    Ko = arrhenius(450, 36.0,  Tc),
    Kp = arrhenius(80,  36.5,  Tc),
    gamma_star = arrhenius(0.5, 24.82, Tc),
    O = 210
  )
}

zhou_fit_curve <- function(Ci, A_obs, Tleaf_C, Pa_kPa, CaL = 80, CaH = 500) {
  kin <- calc_kinetics(Tleaf_C)
  Km  <- kin$Kc * (1 + kin$O / kin$Ko)

  cost_fn <- function(par) {
    Vcmax25 <- par[1]; J25 <- par[2]; Vpmax25 <- par[3]; Rd <- par[4]; gm <- par[5]
    if (Vcmax25 <= 0 || J25 <= 0 || Vpmax25 <= 0 || gm <= 0) return(rep(1e6, length(Ci)))
    Vcmax <- arrhenius(Vcmax25, 58.52, Tleaf_C)
    Vpmax <- arrhenius(Vpmax25, 75.0,  Tleaf_C)
    J     <- peaked_arrhenius(J25, 50.0, 200.0, 0.650, Tleaf_C)
    gbs   <- 0.003; x <- 0.4
    An_pred <- numeric(length(Ci))
    for (j in seq_along(Ci)) {
      ci <- Ci[j]; An_g <- 5
      for (iter in 1:30) {
        Cm  <- max(ci - An_g / gm, 0.1)
        Vpc <- Vpmax * Cm / (Cm + kin$Kp)
        Cbs <- max((Vpc - An_g + gbs * Cm) / gbs, 0.1)
        Ac  <- Vcmax * (Cbs - kin$gamma_star) / (Cbs + Km) - Rd
        Aj  <- ((1 - x) * J / 3) * (Cbs - kin$gamma_star) / (Cbs + 7 * kin$gamma_star / 3) - Rd
        An_new <- if (ci <= CaL) Ac else if (ci >= CaH) Aj else min(Ac, Aj)
        if (abs(An_new - An_g) < 0.01) break
        An_g <- 0.5 * An_g + 0.5 * An_new
      }
      An_pred[j] <- An_new
    }
    An_pred - A_obs
  }

  Amax <- max(A_obs, na.rm = TRUE)
  low_idx <- which(Ci < 100 & Ci > 10)
  init_slope <- if (length(low_idx) >= 2) coef(lm(A_obs[low_idx] ~ Ci[low_idx]))[2] else 0.3

  starts <- list(
    c(Amax * 1.5, Amax * 2, init_slope * 150, Amax * 0.05, 3),
    c(Amax * 2,   Amax * 3, init_slope * 200, 2, 5),
    c(Amax,       Amax * 1.5, init_slope * 100, 0.5, 1.5),
    c(30, 60, 40, 1.5, 2)
  )
  starts <- lapply(starts, function(s) pmax(s, c(1, 1, 1, -3, 0.1)))

  best_fit <- NULL; best_ss <- Inf
  for (s in starts) {
    tryCatch({
      fit <- nls.lm(par = s, fn = cost_fn,
                    lower = c(1, 1, 1, -3, 0.1), upper = c(200, 500, 200, 20, 50),
                    control = nls.lm.control(maxiter = 500, nprint = 0))
      ss <- sum(fit$fvec^2)
      if (ss < best_ss) { best_fit <- fit; best_ss <- ss }
    }, error = function(e) {})
  }
  if (is.null(best_fit)) return(NULL)

  p <- coef(best_fit)
  data.frame(Vcmax_at_25_zhou = p[1], J_at_25_zhou = p[2], Vpmax_at_25_zhou = p[3],
             Rd_zhou = p[4], gm_zhou = p[5],
             RMSE_zhou = sqrt(mean(best_fit$fvec^2)), stringsAsFactors = FALSE)
}

# --- 2c. Belinda / plantecophys segmented NLS ---
fAC4v <- function(Vcmax, Vpmax25, Jmax25, PPFD, Ci, Tleaf, RdRatio)
  AciC4(Vcmax = Vcmax, VPMAX25 = Vpmax25, JMAX25 = Jmax25,
        RD0 = RdRatio * Vcmax, PPFD = PPFD, Ci = Ci, Tleaf = Tleaf)$Ac

fAC4j <- function(Vcmax, Vpmax25, Jmax25, PPFD, Ci, Tleaf, Rd0)
  AciC4(Vcmax = Vcmax, VPMAX25 = Vpmax25, JMAX25 = Jmax25,
        RD0 = Rd0, PPFD = PPFD, Ci = Ci, Tleaf = Tleaf)$Aj

fit_c4_belinda <- function(data, RdRatio = 0.01) {
  data <- data %>% filter(!is.na(Ci), !is.na(A), Ci > 0) %>% arrange(Ci)
  n <- nrow(data)
  if (n < 5) return(tibble(Vcmax = NA, Vpmax = NA, Jmax = NA, Rd = NA, RMSE = NA))

  mT <- mean(data$Tleaf, na.rm = TRUE)
  mP <- mean(data$Qin,   na.rm = TRUE)

  ssq <- numeric(n - 4); res <- vector("list", n - 4)
  for (i in 1:(n - 4)) {
    d1 <- data[1:(i + 2), ]; d2 <- data[(i + 3):n, ]
    fit_v <- try(nls(A ~ fAC4v(Vcmax, Vpmax25, 100, Qin, Ci, mT, RdRatio),
                     start = list(Vcmax = 25, Vpmax25 = 20),
                     control = nls.control(warnOnly = TRUE), data = d1), silent = TRUE)
    if (inherits(fit_v, "try-error")) { ssq[i] <- Inf; next }
    vc <- coef(fit_v)[["Vcmax"]]; vp <- coef(fit_v)[["Vpmax25"]]; rd <- RdRatio * vc
    fit_j <- try(nls(A ~ fAC4j(vc, vp, JMAX25, Qin, Ci, mT, rd),
                     start = list(JMAX25 = 100),
                     control = nls.control(warnOnly = TRUE), data = d2), silent = TRUE)
    if (inherits(fit_j, "try-error")) { ssq[i] <- Inf; next }
    j <- coef(fit_j)[["JMAX25"]]
    fitted <- AciC4(Vcmax = vc, VPMAX25 = vp, JMAX25 = j, PPFD = mP,
                    Ci = data$Ci, Tleaf = mT, RD0 = rd)
    ssq[i] <- sum((data$A - fitted$ALEAF)^2)
    res[[i]] <- list(Vcmax = vc, Vpmax = vp, Jmax = j, Rd = rd)
  }
  if (all(is.infinite(ssq))) return(tibble(Vcmax = NA, Vpmax = NA, Jmax = NA, Rd = NA, RMSE = NA))
  best <- which.min(ssq); p <- res[[best]]
  tibble(Vcmax = p$Vcmax, Vpmax = p$Vpmax, Jmax = p$Jmax, Rd = p$Rd,
         RMSE = sqrt(ssq[best] / n))
}

# --- 2d. C4Estimation package Zhou ---
fit_c4_zhou_pkg <- function(data) {
  df_z <- data %>% select(Ci, A) %>% filter(!is.na(Ci), !is.na(A), Ci > 0)
  mT <- mean(data$Tleaf, na.rm = TRUE)
  mP <- mean(data$Pa, na.rm = TRUE); if (is.na(mP)) mP <- 100

  res <- try(suppressWarnings(suppressMessages(
    C4EstimateWithoutCA(ACi = df_z, Tleaf = mT, Patm = mP, alpha1 = 0.15, x = 0.4,
                        CaBreakL = 10, CaBreakH = 50,
                        startp = c(30, 150, 1, 10, 50))
  )), silent = TRUE)

  if (inherits(res, "try-error") || !is.list(res))
    return(tibble(Vcmax = NA, Vpmax = NA, Jmax = NA, Rd = NA, gm = NA, RMSE = NA))

  p25 <- res[[2]]
  tibble(Vcmax = p25[1], Vpmax = p25[5], Jmax = p25[2],
         Rd = p25[3], gm = p25[4], RMSE = res$Objective)
}

# --- 2e. Yuzhen pipeline ---
vpf <- function(Ci, Vpmax, Kp, Rm) Ci * Vpmax / (Ci + Kp) - Rm

non_rect_hyp <- function(Ci, Amax, alpha, theta, Rd) {
  a <- theta; b <- -(alpha * Ci + Amax); cc <- alpha * Ci * Amax
  disc <- b^2 - 4 * a * cc
  (-b - sqrt(pmax(disc, 0))) / (2 * a) - Rd
}

non_rect_hyp_withAp <- function(Ci, Kp, Vpmax, Amax_withAp, theta, Rd, Rm) {
  Ap <- Ci * Vpmax / (Ci + Kp) - Rm
  a <- theta; b <- -(Ap + Amax_withAp); cc <- Ap * Amax_withAp
  disc <- b^2 - 4 * a * cc
  (-b - sqrt(pmax(disc, 0))) / (2 * a) - Rd
}

fit_c4_yuzhen <- function(data) {
  data <- data %>% filter(!is.na(Ci), !is.na(A)) %>% arrange(Ci)
  low  <- subset(data, Ci < 100)
  temp <- mean(data$Tleaf, na.rm = TRUE)
  R <- 0.008314
  Kp      <- 80 * exp((36.3 * (temp - 25)) / (298.15 * R * (temp + 273.15)))
  Rd_calc <- 1.2 * 2^((temp - 25) / 10)
  Rm_calc <- 0.5 * Rd_calc

  fit_low <- try(nls(A ~ vpf(Ci, Vpmax, Kp, Rm_calc), start = list(Vpmax = 25),
                     control = nls.control(warnOnly = TRUE), data = low), silent = TRUE)
  vpm <- if (!inherits(fit_low, "try-error")) coef(fit_low)["Vpmax"] else NA

  fit_all <- try(nls(A ~ non_rect_hyp(Ci, Amax, alpha, 0.7, Rd_calc),
                     start = list(Amax = max(data$A, na.rm = TRUE), alpha = 0.1),
                     control = nls.control(warnOnly = TRUE), data = data), silent = TRUE)
  amx <- if (!inherits(fit_all, "try-error")) coef(fit_all)["Amax"] else NA

  amx_ap <- NA
  if (!is.na(vpm)) {
    fit_ap <- try(nls(A ~ non_rect_hyp_withAp(Ci, Kp, vpm, Amax_withAp, 0.7, Rd_calc, Rm_calc),
                      start = list(Amax_withAp = max(data$A, na.rm = TRUE)),
                      control = nls.control(warnOnly = TRUE), data = data), silent = TRUE)
    if (!inherits(fit_ap, "try-error")) amx_ap <- coef(fit_ap)["Amax_withAp"]
  }
  tibble(Vpmax = unname(vpm), Amax = unname(amx),
         Amax_withAp = unname(amx_ap), Rd = unname(Rd_calc))
}

# --- 2f. Temperature response models ---
june_fn       <- function(T, yopt, Topt, omega) yopt * exp(-((T - Topt) / omega)^2)
parabolic_fn  <- function(T, a, b, cc)          a * T^2 + b * T + cc
peaked_arr_fn <- function(T, yopt, Topt_K, Ea, Ed) {
  Tk <- T + 273.15; R <- 8.314e-3
  dS <- (Ed + R * Topt_K * log(Ea / (Ed - Ea))) / Topt_K
  num    <- exp(Ea * (Tk - Topt_K) / (Topt_K * R * Tk))
  denom  <- 1 + exp((Tk * dS - Ed) / (R * Tk))
  denom0 <- 1 + exp((Topt_K * dS - Ed) / (R * Topt_K))
  yopt * num * denom0 / denom
}

fit_temp_response <- function(temps, values, param_name, group_name) {
  ok <- !is.na(values) & is.finite(values) & values > 0
  Tf <- temps[ok]; Yf <- values[ok]
  if (length(Tf) < 3) return(data.frame(group = group_name, parameter = param_name,
                                         model = "insufficient_data",
                                         Topt = NA, yopt = NA, Tmin = NA, Tmax = NA,
                                         Tbreadth = NA, rsq = NA, omega = NA,
                                         stringsAsFactors = FALSE))
  ymax <- max(Yf); tmax_obs <- Tf[which.max(Yf)]
  Tseq <- seq(10, 55, 0.1)
  results <- list()

  # June Gaussian
  tryCatch({
    fit <- nlsLM(Y ~ yopt * exp(-((T - Topt) / omega)^2),
                 data = data.frame(T = Tf, Y = Yf),
                 start = list(yopt = ymax, Topt = tmax_obs, omega = 8),
                 lower = c(0, 15, 1), upper = c(ymax * 3, 55, 30),
                 control = nls.lm.control(maxiter = 200))
    p <- coef(fit); rsq <- 1 - sum(residuals(fit)^2) / sum((Yf - mean(Yf))^2)
    pred <- june_fn(Tseq, p["yopt"], p["Topt"], p["omega"])
    above <- which(pred >= p["yopt"] * 0.5)
    results[["June"]] <- data.frame(
      group = group_name, parameter = param_name, model = "June_Gaussian",
      Topt = p["Topt"], yopt = p["yopt"],
      Tmin = if (length(above)) Tseq[min(above)] else NA,
      Tmax = if (length(above)) Tseq[max(above)] else NA,
      Tbreadth = if (length(above)) Tseq[max(above)] - Tseq[min(above)] else NA,
      rsq = rsq, omega = p["omega"], stringsAsFactors = FALSE)
  }, error = function(e) {})

  # Parabolic
  tryCatch({
    fit <- lm(Y ~ poly(T, 2, raw = TRUE), data = data.frame(T = Tf, Y = Yf))
    p <- coef(fit); a <- p[3]; b <- p[2]
    if (a < 0) {
      Topt <- -b / (2 * a); yopt <- predict(fit, newdata = data.frame(T = Topt))
      pred <- predict(fit, newdata = data.frame(T = Tseq))
      above <- which(pred >= as.numeric(yopt) * 0.5)
      results[["Parabolic"]] <- data.frame(
        group = group_name, parameter = param_name, model = "Parabolic",
        Topt = Topt, yopt = as.numeric(yopt),
        Tmin = if (length(above)) Tseq[min(above)] else NA,
        Tmax = if (length(above)) Tseq[max(above)] else NA,
        Tbreadth = if (length(above)) Tseq[max(above)] - Tseq[min(above)] else NA,
        rsq = summary(fit)$r.squared, omega = NA, stringsAsFactors = FALSE)
    }
  }, error = function(e) {})

  # Peaked Arrhenius
  tryCatch({
    fit <- nlsLM(Y ~ peaked_arr_fn(T, yopt, Topt_K, Ea, Ed),
                 data = data.frame(T = Tf, Y = Yf),
                 start = list(yopt = ymax, Topt_K = tmax_obs + 273.15, Ea = 50, Ed = 200),
                 lower = c(0, 288, 10, 50), upper = c(ymax * 3, 328, 200, 500),
                 control = nls.lm.control(maxiter = 500))
    p <- coef(fit); rsq <- 1 - sum(residuals(fit)^2) / sum((Yf - mean(Yf))^2)
    pred <- peaked_arr_fn(Tseq, p["yopt"], p["Topt_K"], p["Ea"], p["Ed"])
    above <- which(pred >= p["yopt"] * 0.5)
    results[["Arrhenius"]] <- data.frame(
      group = group_name, parameter = param_name, model = "Peaked_Arrhenius",
      Topt = p["Topt_K"] - 273.15, yopt = p["yopt"],
      Tmin = if (length(above)) Tseq[min(above)] else NA,
      Tmax = if (length(above)) Tseq[max(above)] else NA,
      Tbreadth = if (length(above)) Tseq[max(above)] - Tseq[min(above)] else NA,
      rsq = rsq, omega = NA, stringsAsFactors = FALSE)
  }, error = function(e) {})

  if (length(results) == 0)
    return(data.frame(group = group_name, parameter = param_name,
                      model = "all_failed", Topt = NA, yopt = NA,
                      Tmin = NA, Tmax = NA, Tbreadth = NA,
                      rsq = NA, omega = NA, stringsAsFactors = FALSE))
  bind_rows(results)
}

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — FIT ALL 8 METHODS
# ═══════════════════════════════════════════════════════════════════════════════

cat("====== FITTING ALL 8 METHODS ON", length(curve_ids), "CURVES ======\n\n")

# Storage
res_rubisco  <- res_light <- res_vpmax <- res_hyp <- res_zhou <- list()
res_belinda  <- res_zhou_pkg <- res_yuzhen <- list()

for (i in seq_along(curve_ids)) {
  cid  <- curve_ids[i]
  base <- parse_curve(cid)
  sub_d <- d[d$Curve_ID == cid, ]
  sub_d_sorted <- sub_d[order(sub_d$Ci), ]
  cat("Curve", i, "/", length(curve_ids), ":", cid, "\n")

  # --- PhotoGEA subset ---
  idx      <- which(gasex_data[, "curve_identifier"] == cid)
  sub_exdf <- gasex_data[idx, , TRUE]

  # 1. PhotoGEA Rubisco-limited
  tryCatch({
    fit <- fit_c4_aci(sub_exdf, Ca_atmospheric = 420,
                      a_column_name = "A", ci_column_name = "Ci", ca_column_name = "Ca",
                      fit_options = list(Vcmax_at_25 = "fit", Vpmax_at_25 = "fit",
                                         RL_at_25 = "fit", Vpr = 1000, J_at_25 = 1000),
                      remove_unreliable_param = 0)
    p <- fit$parameters; row <- base
    row$Vcmax_at_25_rubisco <- p[1, "Vcmax_at_25"]
    row$Vpmax_at_25_rubisco <- p[1, "Vpmax_at_25"]
    row$RL_at_25_rubisco    <- p[1, "RL_at_25"]
    row$RMSE_rubisco <- sqrt(mean((fit$fits[, "A_fit"] - fit$fits[, "A"])^2, na.rm = TRUE))
    res_rubisco[[i]] <- row
  }, error = function(e) res_rubisco[[i]] <<- NULL)

  # 2. PhotoGEA ET-limited
  tryCatch({
    fit <- fit_c4_aci(sub_exdf, Ca_atmospheric = 420,
                      a_column_name = "A", ci_column_name = "Ci", ca_column_name = "Ca",
                      fit_options = list(Vcmax_at_25 = 1000, Vpmax_at_25 = "fit",
                                         RL_at_25 = "fit", Vpr = 1000, J_at_25 = "fit"),
                      remove_unreliable_param = 0)
    p <- fit$parameters; row <- base
    row$J_at_25_light      <- p[1, "J_at_25"]
    row$Vpmax_at_25_light  <- p[1, "Vpmax_at_25"]
    row$RL_at_25_light     <- p[1, "RL_at_25"]
    row$RMSE_light <- sqrt(mean((fit$fits[, "A_fit"] - fit$fits[, "A"])^2, na.rm = TRUE))
    res_light[[i]] <- row
  }, error = function(e) res_light[[i]] <<- NULL)

  # 3. PhotoGEA Low-Ci Vpmax
  sub_low <- sub_exdf[sub_exdf[, "Ci"] <= 100, , TRUE]
  if (nrow(sub_low) >= 3) {
    tryCatch({
      fit <- fit_c4_aci(sub_low, Ca_atmospheric = 420,
                        a_column_name = "A", ci_column_name = "Ci", ca_column_name = "Ca",
                        fit_options = list(Vcmax_at_25 = 1000, Vpr = 1000, J_at_25 = 1000,
                                           alpha_psii = 0, gbs = 0, gmc_at_25 = Inf,
                                           Vpmax_at_25 = "fit", RL_at_25 = "fit"),
                        remove_unreliable_param = 0)
      p <- fit$parameters; row <- base
      row$Vpmax_at_25_lowCi <- p[1, "Vpmax_at_25"]
      row$RL_at_25_lowCi    <- p[1, "RL_at_25"]
      row$RMSE_lowCi <- sqrt(mean((fit$fits[, "A_fit"] - fit$fits[, "A"])^2, na.rm = TRUE))
      res_vpmax[[i]] <- row
    }, error = function(e) res_vpmax[[i]] <<- NULL)
  }

  # 4. PhotoGEA Hyperbola
  tryCatch({
    fit <- fit_c4_aci_hyperbola(sub_exdf, a_column_name = "A", ci_column_name = "Ci")
    p <- fit$parameters; row <- base
    row$Vmax_hyp         <- p[1, "Vmax"]
    row$c4_slope_hyp     <- p[1, "c4_slope"]
    row$c4_curvature_hyp <- p[1, "c4_curvature"]
    row$rL_hyp           <- p[1, "rL"]
    row$RMSE_hyp <- sqrt(mean((fit$fits[, "A_fit"] - fit$fits[, "A"])^2, na.rm = TRUE))
    res_hyp[[i]] <- row
  }, error = function(e) res_hyp[[i]] <<- NULL)

  # 5. Custom Zhou 2019
  tryCatch({
    z <- zhou_fit_curve(sub_d_sorted$Ci, sub_d_sorted$Photo,
                        mean(sub_d_sorted$Tleaf, na.rm = TRUE),
                        mean(sub_d_sorted$Meas.Pa, na.rm = TRUE))
    if (!is.null(z)) res_zhou[[i]] <- cbind(base, z)
  }, error = function(e) res_zhou[[i]] <<- NULL)

  # 6. Belinda / plantecophys
  tryCatch({
    b <- fit_c4_belinda(sub_d)
    res_belinda[[i]] <- cbind(base, data.frame(
      Vcmax_belinda = b$Vcmax, Vpmax_belinda = b$Vpmax,
      Jmax_belinda = b$Jmax, Rd_belinda = b$Rd, RMSE_belinda = b$RMSE))
  }, error = function(e) {
    res_belinda[[i]] <<- cbind(base, data.frame(
      Vcmax_belinda = NA, Vpmax_belinda = NA,
      Jmax_belinda = NA, Rd_belinda = NA, RMSE_belinda = NA))
  })

  # 7. C4Estimation Zhou
  tryCatch({
    zp <- fit_c4_zhou_pkg(sub_d)
    res_zhou_pkg[[i]] <- cbind(base, data.frame(
      Vcmax_zhou_pkg = zp$Vcmax, Vpmax_zhou_pkg = zp$Vpmax,
      Jmax_zhou_pkg = zp$Jmax, Rd_zhou_pkg = zp$Rd,
      gm_zhou_pkg = zp$gm, RMSE_zhou_pkg = zp$RMSE))
  }, error = function(e) {
    res_zhou_pkg[[i]] <<- cbind(base, data.frame(
      Vcmax_zhou_pkg = NA, Vpmax_zhou_pkg = NA,
      Jmax_zhou_pkg = NA, Rd_zhou_pkg = NA,
      gm_zhou_pkg = NA, RMSE_zhou_pkg = NA))
  })

  # 8. Yuzhen
  tryCatch({
    y <- fit_c4_yuzhen(sub_d)
    res_yuzhen[[i]] <- cbind(base, data.frame(
      Vpmax_yuzhen = y$Vpmax, Amax_yuzhen = y$Amax,
      Amax_withAp_yuzhen = y$Amax_withAp, Rd_yuzhen = y$Rd))
  }, error = function(e) {
    res_yuzhen[[i]] <<- cbind(base, data.frame(
      Vpmax_yuzhen = NA, Amax_yuzhen = NA,
      Amax_withAp_yuzhen = NA, Rd_yuzhen = NA))
  })
}

# Compile
df_rubisco  <- bind_rows(Filter(Negate(is.null), res_rubisco))
df_light    <- bind_rows(Filter(Negate(is.null), res_light))
df_vpmax    <- bind_rows(Filter(Negate(is.null), res_vpmax))
df_hyp      <- bind_rows(Filter(Negate(is.null), res_hyp))
df_zhou     <- bind_rows(Filter(Negate(is.null), res_zhou))
df_belinda  <- bind_rows(res_belinda)
df_zhou_pkg <- bind_rows(res_zhou_pkg)
df_yuzhen   <- bind_rows(res_yuzhen)

cat("\n=== Success rates ===\n")
cat("PhotoGEA Rubisco:", nrow(df_rubisco),  "/", length(curve_ids), "\n")
cat("PhotoGEA ET:     ", nrow(df_light),    "/", length(curve_ids), "\n")
cat("PhotoGEA Low-Ci: ", nrow(df_vpmax),    "/", length(curve_ids), "\n")
cat("PhotoGEA Hyp:    ", nrow(df_hyp),      "/", length(curve_ids), "\n")
cat("Custom Zhou:     ", nrow(df_zhou),     "/", length(curve_ids), "\n")
cat("Belinda:         ", sum(!is.na(df_belinda$Vcmax_belinda)), "/", length(curve_ids), "\n")
cat("C4Estimation:    ", sum(!is.na(df_zhou_pkg$Vcmax_zhou_pkg)), "/", length(curve_ids), "\n")
cat("Yuzhen:          ", sum(!is.na(df_yuzhen$Vpmax_yuzhen)), "/", length(curve_ids), "\n\n")

# Save individual method CSVs
write.csv(df_rubisco,  outpath("photogea_rubisco_fits.csv"),  row.names = FALSE)
write.csv(df_light,    outpath("photogea_light_fits.csv"),    row.names = FALSE)
write.csv(df_vpmax,    outpath("photogea_vpmax_fits.csv"),    row.names = FALSE)
write.csv(df_hyp,      outpath("photogea_hyp_fits.csv"),      row.names = FALSE)
write.csv(df_zhou,     outpath("photogea_zhou_fits.csv"),     row.names = FALSE)
write.csv(df_belinda,  outpath("belinda_fits.csv"),           row.names = FALSE)
write.csv(df_zhou_pkg, outpath("c4estimation_zhou_fits.csv"), row.names = FALSE)
write.csv(df_yuzhen,   outpath("yuzhen_fits.csv"),            row.names = FALSE)

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — MERGE INTO MASTER TABLE + SELECT BEST PARAMS
# ═══════════════════════════════════════════════════════════════════════════════

cat("=== Building master comparison table ===\n")

# Start with Amax
amax_df <- d %>% group_by(Curve_ID) %>% summarise(Amax_obs = max(Photo, na.rm = TRUE), .groups = "drop")
master <- data.frame(Curve_ID = curve_ids, stringsAsFactors = FALSE) %>%
  mutate(Plant_ID = sub("_.*", "", Curve_ID),
         Temp     = as.numeric(gsub("[^0-9]", "", sub("^[^_]+_", "", Curve_ID))),
         accession = sub("-[a-z]$", "", Plant_ID)) %>%
  left_join(amax_df, by = "Curve_ID")

safe_join <- function(master, df, cols, by = "Curve_ID") {
  if (nrow(df) > 0 && any(cols %in% names(df)))
    left_join(master, df %>% select(any_of(c(by, cols))), by = by)
  else master
}

master <- safe_join(master, df_rubisco, c("Vcmax_at_25_rubisco", "Vpmax_at_25_rubisco", "RL_at_25_rubisco", "RMSE_rubisco"))
master <- safe_join(master, df_light,   c("J_at_25_light", "Vpmax_at_25_light", "RL_at_25_light", "RMSE_light"))
master <- safe_join(master, df_vpmax,   c("Vpmax_at_25_lowCi", "RL_at_25_lowCi", "RMSE_lowCi"))
master <- safe_join(master, df_hyp,     c("Vmax_hyp", "c4_slope_hyp", "c4_curvature_hyp", "rL_hyp", "RMSE_hyp"))
master <- safe_join(master, df_zhou,    c("Vcmax_at_25_zhou", "J_at_25_zhou", "Vpmax_at_25_zhou", "Rd_zhou", "gm_zhou", "RMSE_zhou"))
master <- safe_join(master, df_belinda, c("Vcmax_belinda", "Vpmax_belinda", "Jmax_belinda", "Rd_belinda", "RMSE_belinda"))
master <- safe_join(master, df_zhou_pkg, c("Vcmax_zhou_pkg", "Vpmax_zhou_pkg", "Jmax_zhou_pkg", "Rd_zhou_pkg", "gm_zhou_pkg", "RMSE_zhou_pkg"))
master <- safe_join(master, df_yuzhen,  c("Vpmax_yuzhen", "Amax_yuzhen", "Amax_withAp_yuzhen", "Rd_yuzhen"))

write.csv(master, outpath("all_8_methods_comparison.csv"), row.names = FALSE)
cat("Master table:", nrow(master), "rows x", ncol(master), "cols\n")

# Best parameter selection
safe_col <- function(df, col) if (col %in% names(df)) df[[col]] else rep(NA_real_, nrow(df))

best_params <- master %>% mutate(
  Vpmax_at_25 = coalesce(safe_col(., "Vpmax_at_25_lowCi"), safe_col(., "Vpmax_at_25_zhou"),
                          safe_col(., "Vpmax_at_25_rubisco"), safe_col(., "Vpmax_at_25_light")),
  Vcmax_at_25 = coalesce(safe_col(., "Vcmax_at_25_rubisco"), safe_col(., "Vcmax_at_25_zhou")),
  J_at_25     = coalesce(safe_col(., "J_at_25_light"), safe_col(., "J_at_25_zhou")),
  Rd          = coalesce(safe_col(., "Rd_zhou"), safe_col(., "RL_at_25_rubisco"),
                          safe_col(., "RL_at_25_light"), safe_col(., "RL_at_25_lowCi")),
  gm      = safe_col(., "gm_zhou"),
  init_CE = safe_col(., "c4_slope_hyp"),
  Amax    = Amax_obs
) %>%
  select(Curve_ID, Plant_ID, Temp, accession,
         Amax, Vpmax_at_25, Vcmax_at_25, J_at_25, Rd, gm, init_CE) %>%
  mutate(
    Vpmax_at_25 = ifelse(Vpmax_at_25 < 3 | Vpmax_at_25 > 100, NA, Vpmax_at_25),
    Vcmax_at_25 = ifelse(Vcmax_at_25 < 0.5 | Vcmax_at_25 > 100, NA, Vcmax_at_25),
    J_at_25     = ifelse(J_at_25 < 5 | J_at_25 > 400, NA, J_at_25),
    Rd          = ifelse(Rd < -5 | Rd > 15, NA, Rd),
    gm          = ifelse(!is.na(gm) & (gm < 0.1 | gm > 45), NA, gm),
    init_CE     = ifelse(init_CE > 2 | init_CE < 0, NA, init_CE)
  )

write.csv(best_params, outpath("best_params.csv"), row.names = FALSE)

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 5 — ACCESSION MEANS
# ═══════════════════════════════════════════════════════════════════════════════

se <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))

acc_means <- best_params %>%
  group_by(accession, Temp) %>%
  summarise(n = n(),
            Amax_mean = mean(Amax, na.rm = TRUE), Amax_se = se(Amax),
            Vpmax_mean = mean(Vpmax_at_25, na.rm = TRUE), Vpmax_se = se(Vpmax_at_25),
            Vcmax_mean = mean(Vcmax_at_25, na.rm = TRUE), Vcmax_se = se(Vcmax_at_25),
            J_mean = mean(J_at_25, na.rm = TRUE), J_se = se(J_at_25),
            Rd_mean = mean(Rd, na.rm = TRUE), Rd_se = se(Rd),
            init_CE_mean = mean(init_CE, na.rm = TRUE), init_CE_se = se(init_CE),
            .groups = "drop")

write.csv(acc_means, outpath("accession_means.csv"), row.names = FALSE)
cat("\nAccession means saved\n")

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 6 — TEMPERATURE RESPONSE FITTING
# ═══════════════════════════════════════════════════════════════════════════════

cat("\n====== TEMPERATURE RESPONSE ======\n")

param_cols  <- c("Amax_mean", "Vpmax_mean", "Vcmax_mean", "J_mean")
param_names <- c("Amax", "Vpmax_at_25", "Vcmax_at_25", "J_at_25")

# Per accession
all_acc_fits <- list(); k <- 1
for (acc in unique(acc_means$accession)) {
  sub <- acc_means[acc_means$accession == acc, ]
  for (j in seq_along(param_cols)) {
    all_acc_fits[[k]] <- fit_temp_response(sub$Temp, sub[[param_cols[j]]], param_names[j], acc)
    k <- k + 1
  }
}
acc_temp_fits <- bind_rows(all_acc_fits)
write.csv(acc_temp_fits, outpath("accession_temp_response.csv"), row.names = FALSE)

# Per plant
plant_param_cols <- c("Amax", "Vpmax_at_25", "Vcmax_at_25", "J_at_25")
all_plant_fits <- list(); k <- 1
for (pid in unique(best_params$Plant_ID)) {
  sub <- best_params[best_params$Plant_ID == pid, ]
  for (j in seq_along(plant_param_cols)) {
    all_plant_fits[[k]] <- fit_temp_response(sub$Temp, sub[[plant_param_cols[j]]],
                                              plant_param_cols[j], pid)
    k <- k + 1
  }
}
plant_temp_fits <- bind_rows(all_plant_fits)
write.csv(plant_temp_fits, outpath("plant_temp_response.csv"), row.names = FALSE)

# Topt summary per accession
best_plant_fits <- plant_temp_fits %>% filter(!is.na(rsq)) %>%
  group_by(group, parameter) %>% slice_max(rsq, n = 1) %>% ungroup()

topt_summary <- best_plant_fits %>%
  mutate(accession = sub("-[a-z]$", "", group)) %>%
  group_by(accession, parameter) %>%
  summarise(n_plants = n(),
            Topt_mean = mean(Topt, na.rm = TRUE), Topt_se = se(Topt),
            yopt_mean = mean(yopt, na.rm = TRUE), yopt_se = se(yopt),
            Tmin_mean = mean(Tmin, na.rm = TRUE), Tmin_se = se(Tmin),
            Tmax_mean = mean(Tmax, na.rm = TRUE), Tmax_se = se(Tmax),
            Tbreadth_mean = mean(Tbreadth, na.rm = TRUE), Tbreadth_se = se(Tbreadth),
            .groups = "drop")
write.csv(topt_summary, outpath("topt_summary.csv"), row.names = FALSE)

# Initial slopes (25-35 C)
init_slopes <- best_params %>% filter(Temp <= 35) %>%
  group_by(Plant_ID) %>%
  summarise(accession = first(accession),
            slope_A_per_C = ifelse(n() >= 2, coef(lm(Amax ~ Temp))[2], NA),
            slope_Vpmax_per_C = ifelse(sum(!is.na(Vpmax_at_25)) >= 2,
                                        coef(lm(Vpmax_at_25 ~ Temp, na.action = na.omit))[2], NA),
            .groups = "drop")
write.csv(init_slopes, outpath("initial_slopes.csv"), row.names = FALSE)

cat("Temperature response files saved\n")

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 7 — DIAGNOSTIC PLOTS
# ═══════════════════════════════════════════════════════════════════════════════

cat("\n====== GENERATING PLOTS ======\n")

theme_pub <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey90"),
        legend.position = "bottom")
acc_colors <- c("pw" = "#E41A1C", "syd" = "#377EB8", "utas" = "#4DAF4A")
method_colors <- c(
  "PhotoGEA_Rubisco" = "#E41A1C", "PhotoGEA_LowCi" = "#377EB8",
  "PhotoGEA_Light"   = "#4DAF4A", "Custom_Zhou"     = "#984EA3",
  "Hyperbola"        = "#FF7F00", "Belinda_plantecophys" = "#A65628",
  "C4Estimation_Zhou" = "#F781BF", "Yuzhen" = "#999999")

# ---- 7a. Vpmax boxplot across 8 methods ----
vpmax_cols_map <- c(
  PhotoGEA_Rubisco     = "Vpmax_at_25_rubisco",
  PhotoGEA_LowCi       = "Vpmax_at_25_lowCi",
  PhotoGEA_Light       = "Vpmax_at_25_light",
  Custom_Zhou          = "Vpmax_at_25_zhou",
  Hyperbola            = "Vmax_hyp",
  Belinda_plantecophys = "Vpmax_belinda",
  C4Estimation_Zhou    = "Vpmax_zhou_pkg",
  Yuzhen               = "Vpmax_yuzhen")

vpmax_long <- master %>%
  select(Curve_ID, Plant_ID, Temp, accession, all_of(unname(vpmax_cols_map))) %>%
  pivot_longer(all_of(unname(vpmax_cols_map)), names_to = "col", values_to = "Vpmax") %>%
  mutate(method = names(vpmax_cols_map)[match(col, vpmax_cols_map)]) %>%
  filter(!is.na(Vpmax))

p1 <- ggplot(vpmax_long %>% filter(Vpmax < 150),
             aes(x = method, y = Vpmax, fill = method)) +
  geom_boxplot(outlier.size = 0.8) +
  scale_fill_manual(values = method_colors) +
  theme_pub + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
                    legend.position = "none") +
  labs(title = "Vpmax by Fitting Method (filtered < 150)", x = "",
       y = expression(V[pmax]~"("*mu*mol~m^{-2}~s^{-1}*")"))
ggsave(outpath("plot_01_vpmax_boxplot.png"), p1, width = 10, height = 6, dpi = 150)

# ---- 7b. Vpmax temperature response by method and accession ----
vpmax_acc <- vpmax_long %>% filter(Vpmax < 120) %>%
  group_by(method, accession, Temp) %>% summarise(Vpmax = mean(Vpmax, na.rm = TRUE), .groups = "drop")

p2 <- ggplot(vpmax_acc, aes(x = Temp, y = Vpmax, color = method)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  facet_wrap(~accession) +
  scale_color_manual(values = method_colors) +
  theme_pub + theme(legend.text = element_text(size = 7)) +
  labs(title = "Vpmax Temperature Response by Method and Accession",
       x = expression("Temperature ("*degree*C*")"),
       y = expression(V[pmax]~"("*mu*mol~m^{-2}~s^{-1}*")"), color = "Method")
ggsave(outpath("plot_02_vpmax_temp_by_method.png"), p2, width = 12, height = 7, dpi = 150)

# ---- 7c. RMSE boxplot ----
rmse_cols_map <- c(
  PhotoGEA_Rubisco     = "RMSE_rubisco", PhotoGEA_Light = "RMSE_light",
  PhotoGEA_LowCi       = "RMSE_lowCi",   Hyperbola       = "RMSE_hyp",
  Custom_Zhou          = "RMSE_zhou",    Belinda_plantecophys = "RMSE_belinda",
  C4Estimation_Zhou    = "RMSE_zhou_pkg")

rmse_long <- master %>%
  select(Curve_ID, Temp, accession, any_of(unname(rmse_cols_map))) %>%
  pivot_longer(any_of(unname(rmse_cols_map)), names_to = "col", values_to = "RMSE") %>%
  mutate(method = names(rmse_cols_map)[match(col, rmse_cols_map)]) %>%
  filter(!is.na(RMSE))

p3 <- ggplot(rmse_long %>% filter(RMSE < 10), aes(x = method, y = RMSE, fill = method)) +
  geom_boxplot(outlier.size = 0.8) +
  scale_fill_manual(values = method_colors) +
  theme_pub + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
                    legend.position = "none") +
  labs(title = "RMSE by Fitting Method", x = "", y = "RMSE")
ggsave(outpath("plot_03_rmse_boxplot.png"), p3, width = 10, height = 6, dpi = 150)

# ---- 7d. Temperature response curves — best params (June Gaussian fits) ----
Tseq <- seq(20, 50, 0.5)
june_fits <- acc_temp_fits %>% filter(model == "June_Gaussian")

make_temp_plot <- function(param, ylab_expr, title_txt) {
  fits_sub <- june_fits %>% filter(parameter == param)
  if (nrow(fits_sub) == 0) return(NULL)
  pred <- do.call(rbind, lapply(1:nrow(fits_sub), function(i) {
    r <- fits_sub[i, ]
    data.frame(Temp = Tseq, pred = june_fn(Tseq, r$yopt, r$Topt, r$omega),
               accession = r$group, stringsAsFactors = FALSE)
  }))
  p <- ggplot() +
    geom_point(data = best_params, aes_string(x = "Temp", y = param, color = "accession"),
               alpha = 0.5, size = 2) +
    geom_line(data = pred, aes(x = Temp, y = pred, color = accession),
              linewidth = 1, linetype = "dashed") +
    scale_color_manual(values = acc_colors, name = "Accession") +
    labs(title = title_txt, x = expression("Temperature ("*degree*C*")"), y = ylab_expr) +
    theme_pub
  p
}

p_amax  <- make_temp_plot("Amax",        expression(A[max]),            "Amax Temperature Response")
p_vpmax <- make_temp_plot("Vpmax_at_25", expression(V[pmax]~at~25*degree*C), "Vpmax Temperature Response")
p_vcmax <- make_temp_plot("Vcmax_at_25", expression(V[cmax]~at~25*degree*C), "Vcmax Temperature Response")
p_j     <- make_temp_plot("J_at_25",     expression(J~at~25*degree*C),       "J Temperature Response")

if (!is.null(p_amax))  ggsave(outpath("plot_04_amax_temp.png"),  p_amax,  width = 10, height = 6, dpi = 150)
if (!is.null(p_vpmax)) ggsave(outpath("plot_05_vpmax_temp.png"), p_vpmax, width = 10, height = 6, dpi = 150)
if (!is.null(p_vcmax)) ggsave(outpath("plot_06_vcmax_temp.png"), p_vcmax, width = 10, height = 6, dpi = 150)
if (!is.null(p_j))     ggsave(outpath("plot_07_J_temp.png"),     p_j,     width = 10, height = 6, dpi = 150)

# ---- 7e. Topt and Tbreadth bars ----
topt_plot <- topt_summary %>%
  filter(parameter %in% c("Amax", "Vpmax_at_25", "Vcmax_at_25", "J_at_25"))

p_topt <- ggplot(topt_plot, aes(x = parameter, y = Topt_mean, fill = accession)) +
  geom_col(position = position_dodge(0.7), width = 0.6, alpha = 0.8) +
  geom_errorbar(aes(ymin = Topt_mean - Topt_se, ymax = Topt_mean + Topt_se),
                position = position_dodge(0.7), width = 0.2) +
  scale_fill_manual(values = acc_colors) +
  labs(title = "Optimal Temperature (Topt) by Parameter and Accession",
       x = "Parameter", y = expression("Topt ("*degree*C*")")) +
  theme_pub + coord_cartesian(ylim = c(15, 45))
ggsave(outpath("plot_08_topt.png"), p_topt, width = 10, height = 6, dpi = 150)

p_tbr <- ggplot(topt_plot, aes(x = parameter, y = Tbreadth_mean, fill = accession)) +
  geom_col(position = position_dodge(0.7), width = 0.6, alpha = 0.8) +
  geom_errorbar(aes(ymin = Tbreadth_mean - Tbreadth_se, ymax = Tbreadth_mean + Tbreadth_se),
                position = position_dodge(0.7), width = 0.2) +
  scale_fill_manual(values = acc_colors) +
  labs(title = "Thermal Breadth (>50% of max)", x = "Parameter",
       y = expression("Thermal Breadth ("*degree*C*")")) +
  theme_pub
ggsave(outpath("plot_09_tbreadth.png"), p_tbr, width = 10, height = 6, dpi = 150)

# ---- 7f. Multi-panel accession means ----
dodge <- position_dodge(1)
pa <- ggplot(acc_means, aes(Temp, Amax_mean, color = accession)) +
  geom_pointrange(aes(ymin = Amax_mean - Amax_se, ymax = Amax_mean + Amax_se), position = dodge) +
  geom_line(position = dodge) + scale_color_manual(values = acc_colors) +
  labs(y = expression(A[max]), x = "") + theme_pub + theme(legend.position = "none")

pv <- ggplot(acc_means, aes(Temp, Vpmax_mean, color = accession)) +
  geom_pointrange(aes(ymin = Vpmax_mean - Vpmax_se, ymax = Vpmax_mean + Vpmax_se), position = dodge) +
  geom_line(position = dodge) + scale_color_manual(values = acc_colors) +
  labs(y = expression(V[pmax]~at~25*degree*C), x = "") + theme_pub + theme(legend.position = "none")

pc <- ggplot(acc_means, aes(Temp, Vcmax_mean, color = accession)) +
  geom_pointrange(aes(ymin = Vcmax_mean - Vcmax_se, ymax = Vcmax_mean + Vcmax_se), position = dodge) +
  geom_line(position = dodge) + scale_color_manual(values = acc_colors) +
  labs(y = expression(V[cmax]~at~25*degree*C), x = expression("Temp ("*degree*C*")")) +
  theme_pub + theme(legend.position = "none")

pj <- ggplot(acc_means, aes(Temp, J_mean, color = accession)) +
  geom_pointrange(aes(ymin = J_mean - J_se, ymax = J_mean + J_se), position = dodge) +
  geom_line(position = dodge) + scale_color_manual(values = acc_colors) +
  labs(y = expression(J~at~25*degree*C), x = expression("Temp ("*degree*C*")")) + theme_pub

p_panel <- grid.arrange(pa, pv, pc, pj, ncol = 2,
                        top = "Accession Means vs Temperature")
ggsave(outpath("plot_10_panel_accmeans.png"), p_panel, width = 12, height = 10, dpi = 150)

# ---- 7g. RMSE by temperature ----
rmse_temp <- rmse_long %>% filter(RMSE < 10) %>%
  group_by(method, Temp) %>% summarise(mean_RMSE = mean(RMSE), .groups = "drop")
p_rmse_t <- ggplot(rmse_temp, aes(Temp, mean_RMSE, color = method)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.5) +
  scale_color_manual(values = method_colors) +
  theme_pub + theme(legend.text = element_text(size = 8)) +
  labs(title = "Mean RMSE by Temperature", x = expression("Temperature ("*degree*C*")"),
       y = "Mean RMSE", color = "Method")
ggsave(outpath("plot_11_rmse_by_temp.png"), p_rmse_t, width = 10, height = 6, dpi = 150)

cat("\n====== PIPELINE COMPLETE ======\n")
cat("All outputs in:", normalizePath(OUT_DIR), "\n")
