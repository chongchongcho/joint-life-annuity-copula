# ============================================================
# 06_annuity.R —— 年金现值、ΔA、B（方案 4.4、4.6）
# ============================================================

#' 年金现值（期初给付，k = 0..horizon-1）
annuity_pv <- function(p_joint, v = V_DISCOUNT,
                       payment = PAYMENT, horizon = HORIZON) {
  stopifnot(length(p_joint) >= horizon)
  k <- 0:(horizon - 1)
  sum(payment * v^k * p_joint[k + 1])
}

#' 生成完整价格表（含 ΔA 与 B）
#' 情景顺序：独立基准，随后为 COPULA_MAIN 中每个族的 4 个 tau 情景。
#' 默认配置共 1 + 4 * 4 = 17 行。
#' 字段：copula, tau, theta, annuity_pv, delta_A, B_pct, role。
#' B_pct = (PV_indep - PV_copula) / PV_copula * 100（分母是 Copula 价格）。
build_price_table <- function(joint_surv, params) {
  keys <- unique(joint_surv[, c("copula", "tau")])
  pv <- vapply(seq_len(nrow(keys)), function(i) {
    d <- joint_surv[joint_surv$copula == keys$copula[i] & joint_surv$tau == keys$tau[i], ]
    d <- d[order(d$k), ]
    annuity_pv(d$p_joint)
  }, numeric(1))
  base <- pv[keys$copula == "independence" & keys$tau == 0]
  stopifnot(length(base) == 1L)
  theta <- vapply(seq_len(nrow(keys)), function(i) {
    j <- which(params$copula == keys$copula[i] & params$tau == keys$tau[i])
    if (length(j) == 1L) params$theta[j] else NA_real_
  }, numeric(1))
  role <- ifelse(keys$copula == "independence", "baseline",
          ifelse(keys$tau == TAU_STRESS, "stress", "main"))
  data.frame(copula = keys$copula, tau = keys$tau, theta = theta,
             annuity_pv = pv,
             delta_A = pv - base,
             # B 的分母为 Copula 价格（方案 4.6）
             B_pct = (base - pv) / pv * 100,
             role = role, stringsAsFactors = FALSE)
}
