# ============================================================
# 07_decomposition.R —— δk、dk、Dk、阶段汇总（方案 4.7）
# ============================================================

#' 逐年差异与贴现贡献（k = 0..49）
#' 注意：按本实现约定，结果表包含独立情景（delta_k/dk/Dk 全为 0），
#' 默认包含独立情景及 Clayton/Frank/Gumbel/Gaussian 四族，
#' 共 17 个情景 × 50 个保单年度。
build_yearly_decomp <- function(joint_surv, v = V_DISCOUNT) {
  ind <- joint_surv[joint_surv$copula == "independence", ]
  ind <- ind[order(ind$k), ]
  keys <- unique(joint_surv[, c("copula", "tau")])
  out <- list()
  for (i in seq_len(nrow(keys))) {
    d <- joint_surv[joint_surv$copula == keys$copula[i] & joint_surv$tau == keys$tau[i], ]
    d <- d[order(d$k), ]
    keep <- d$k <= HORIZON - 1L
    kk <- d$k[keep]
    p0 <- ind$p_joint[match(kk, ind$k)]
    pc <- d$p_joint[keep]
    delta <- pc - p0
    dk <- v^kk * delta
    out[[i]] <- data.frame(copula = keys$copula[i], tau = keys$tau[i], k = kk,
                           attained_age = d$attained_age[keep],
                           p_indep = p0, p_copula = pc,
                           base_contrib = v^kk * p0,
                           copula_contrib = v^kk * pc,
                           delta_k = delta, dk = dk, Dk = cumsum(dk))
  }
  do.call(rbind, out)
}

#' 年龄阶段汇总（按到达年龄，左闭右开）
#' stage=1..5 对应 45-54,55-64,65-74,75-84,85-94；独立情景 ΔA=0，
#' 其 share_pct 记为 NA（无法除以 0），sum_dk=0。
build_stage_contrib <- function(yearly_decomp, breaks = STAGE_BREAKS) {
  ns <- length(breaks) - 1L
  keys <- unique(yearly_decomp[, c("copula", "tau")])
  out <- list()
  for (i in seq_len(nrow(keys))) {
    d <- yearly_decomp[yearly_decomp$copula == keys$copula[i] & yearly_decomp$tau == keys$tau[i], ]
    total <- sum(d$dk)
    base_total <- sum(d$base_contrib)
    for (s in 1:ns) {
      inb <- d$attained_age >= breaks[s] & d$attained_age < breaks[s + 1]
      sd <- sum(d$dk[inb])
      base_value <- sum(d$base_contrib[inb])
      copula_value <- sum(d$copula_contrib[inb])
      out[[length(out) + 1]] <- data.frame(
        copula = keys$copula[i], tau = keys$tau[i], stage = s,
        age_from = as.integer(breaks[s]), age_to = as.integer(breaks[s + 1] - 1L),
        k_from = min(d$k[inb]), k_to = max(d$k[inb]),
        base_value = base_value, copula_value = copula_value,
        base_share_pct = base_value / base_total * 100,
        sum_dk = sd,
        share_pct = if (total == 0) NA_real_ else sd / total * 100)
    }
  }
  do.call(rbind, out)
}
