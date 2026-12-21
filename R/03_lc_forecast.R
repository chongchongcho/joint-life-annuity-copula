# ============================================================
# 03_lc_forecast.R —— k_t 外推、mx/qx 预测（方案 4.2）
# ============================================================

#' 带漂移随机游走的中心外推
#'
#' c = (k_T - k_1) / (T - 1)；k_hat_{T+h} = k_T + h * c
forecast_kt <- function(k_t, h = length(FORECAST_YEARS)) {
  Tn <- length(k_t)
  drift <- (k_t[Tn] - k_t[1]) / (Tn - 1)
  k_hat <- as.numeric(k_t[Tn]) + (1:h) * drift
  names(k_hat) <- as.character(FORECAST_YEARS[1:h])
  list(k_hat = k_hat, drift = drift)
}

#' 预测中心死亡率
#'
#' @return 矩阵，行 = 年龄，列 = 年份
predict_mx <- function(fit, k_hat, ages) {
  idx <- match(ages, fit$ages)
  stopifnot(!any(is.na(idx)))
  m <- exp(fit$a_x[idx] + outer(fit$b_x[idx], k_hat))
  dimnames(m) <- list(as.character(ages), names(k_hat))
  m
}

#' 中心死亡率转一年死亡概率（年内恒定死亡力假设）
mx_to_qx <- function(mx) 1 - exp(-mx)

#' 生成 tab_mx_forecast：x ∈ [45, 94]，t ∈ [2021, 2071]，2021 为观测值
#' 字段：year, age, sex, mx_hat, qx_hat, source（observed/forecast）
#' 2021 用观测 m 转 q，2022—2071 为 LC 中心预测（未来 50 年）；
#' 共 50 个年龄 × 51 个年份（2021 + 50 预测年）× 2 性别 = 5100 行
build_mx_forecast <- function(mx_fit, fits, fcs) {
  ages  <- ISSUE_AGE:PRICING_AGE_MAX
  years <- c(BASE_YEAR, FORECAST_YEARS)
  out <- list()
  for (sx in FIT_SEXES) {
    obs <- mx_to_matrix(mx_fit[mx_fit$year == BASE_YEAR, ], sx)[as.character(ages), , drop = FALSE]
    fc  <- predict_mx(fits[[sx]], fcs[[sx]]$k_hat, ages)
    m <- cbind(obs, fc)
    colnames(m) <- as.character(years)
    g <- expand.grid(age = ages, year = years)
    g$mx_hat <- m[cbind(match(g$age, ages), match(g$year, years))]
    g$sex <- sx
    out[[sx]] <- g
  }
  df <- do.call(rbind, out)
  df$qx_hat <- mx_to_qx(df$mx_hat)
  df$source <- ifelse(df$year == BASE_YEAR, "observed", "forecast")
  df <- df[order(match(df$sex, FIT_SEXES), df$year, df$age), c("year", "age", "sex", "mx_hat", "qx_hat", "source")]
  rownames(df) <- NULL
  df
}

#' 将 tab_mx_forecast 的某性别转为 qx 矩阵（行=年龄，列=年份）
#' 后续 04_survival 只通过该矩阵按 (45+j, 2021+j) 对角线取 q，不重新预测
forecast_to_qx_matrix <- function(fc_df, sex) {
  d <- fc_df[fc_df$sex == sex, ]
  ages <- sort(unique(d$age)); years <- sort(unique(d$year))
  m <- matrix(NA_real_, length(ages), length(years),
              dimnames = list(as.character(ages), as.character(years)))
  m[cbind(match(d$age, ages), match(d$year, years))] <- d$qx_hat
  m
}
