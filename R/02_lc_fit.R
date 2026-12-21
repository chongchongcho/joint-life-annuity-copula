# ============================================================
# 02_lc_fit.R —— 分性别 Lee–Carter 拟合与诊断（方案 4.1）
# ============================================================

#' SVD 重标定（施加 sum(b_x)=1, sum(k_t)=0）
#'
#' b_x* = b_x / sum(b_x)
#' k_t* = (k_t - mean(k_t)) * sum(b_x)
#' a_x* = a_x + b_x* * mean(k_t) * sum(b_x)
rescale_lc <- function(a_x, b_x, k_t) {
  sb <- sum(b_x)
  kbar <- mean(k_t)
  b_new <- b_x / sb
  k_new <- (k_t - kbar) * sb
  a_new <- a_x + b_new * kbar * sb
  list(a_x = a_new, b_x = b_new, k_t = k_new)
}

#' 统一 k_t 符号（使 k_t 随时间下降）
#' 说明（第三阶段复核）：在 sum(b_x)=1、sum(k_t)=0 的约束下，SVD 第一
#' 奇异成分的符号已被约束唯一确定；同时翻转 b_x 与 k_t 会令 sum(b_x)=-1，
#' 破坏识别约束。因此这里做方向校验而不是强行翻号；若方向不满足，应停止
#' 并检查数据/分解，而不是在违反约束的情况下继续。
fix_sign <- function(b_x, k_t) {
  if (!(k_t[length(k_t)] < k_t[1])) {
    stop("k_t 未随时间下降；在 sum(b_x)=1 约束下不能靠翻号修正，请检查 LC 拟合方向")
  }
  list(b_x = b_x, k_t = k_t)
}

#' 单性别 Lee-Carter 拟合
fit_lc <- function(mx_mat, ages, years, sex) {
  stopifnot(!any(is.na(mx_mat)), all(mx_mat > 0))
  y <- log(mx_mat)
  Tn <- ncol(y)
  a0 <- rowMeans(y)                 # 去年龄均值
  M  <- y - a0
  sv <- svd(M)
  b0 <- sv$u[, 1]
  k0 <- sv$d[1] * sv$v[, 1]
  rs <- rescale_lc(a0, b0, k0)
  fs <- fix_sign(rs$b_x, rs$k_t)
  a_x <- as.numeric(rs$a_x); b_x <- as.numeric(fs$b_x); k_t <- as.numeric(fs$k_t)
  names(a_x) <- names(b_x) <- as.character(ages)
  names(k_t) <- as.character(years)

  fitted_before <- a0 + outer(b0, k0)
  fitted_after  <- a_x + outer(b_x, k_t)
  resid <- y - fitted_after
  var_explained <- sv$d[1]^2 / sum(sv$d^2)
  rmse <- sqrt(mean(resid^2))

  fit <- list(a_x = a_x, b_x = b_x, k_t = k_t,
              ages = as.integer(ages), years = as.integer(years),
              var_explained = var_explained, rmse = rmse,
              fitted = fitted_after, residuals = resid, sex = sex,
              log_mx = y, singular_values = sv$d,
              rescale_max_abs_diff = max(abs(fitted_before - fitted_after)),
              sum_bx = sum(b_x), sum_kt = sum(k_t))
  fit$diagnostics <- diagnose_lc(fit)
  fit
}

#' 拟合诊断
#'
#' 各年龄段的时间平均残差受 a_x 与 sum(k_t)=0 约束影响，恒接近 0，
#' 不能反映拟合质量。因此这里报告年龄段 RMSE，提供有辨识度的诊断。
diagnose_lc <- function(fit) {
  band_rmse <- vapply(DIAG_AGE_BANDS, function(bd) {
    idx <- fit$ages >= bd[1] & fit$ages <= bd[2]
    sqrt(mean(fit$residuals[idx, ]^2))
  }, numeric(1))
  names(band_rmse) <- vapply(DIAG_AGE_BANDS, function(bd) paste0("rmse_", bd[1], "_", bd[2]), "")
  Tn <- length(fit$k_t)
  drift <- (fit$k_t[Tn] - fit$k_t[1]) / (Tn - 1)
  c(var_explained = fit$var_explained, rmse = fit$rmse,
    drift_c = drift, band_rmse)
}
