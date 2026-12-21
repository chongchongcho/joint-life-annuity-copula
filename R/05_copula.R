# ============================================================
# 05_copula.R —— Kendall's tau 参数换算、生存 Copula 与尾部相依
#
# 支持的族：Clayton、Frank、Gumbel、Gaussian，以及独立基准。
# 对 Gaussian，theta 字段存储相关系数 rho；其余族存储各自的 theta。
# 所有定价计算均通过 survival_copula()，不可直接拿普通 Copula 代替。
# ============================================================

#' Debye 函数 D1(theta) = (1/theta) * integral_0^theta s/(exp(s)-1) ds
#' Frank 族的 Kendall's tau 需要该函数；小参数处使用级数避免 0/0。
.debye1 <- function(theta) {
  f <- function(s) ifelse(abs(s) < 1e-12, 1 - s / 2, s / expm1(s))
  vapply(theta, function(th) {
    if (th == 0) return(1)
    stats::integrate(f, 0, th, rel.tol = 1e-13)$value / th
  }, numeric(1))
}

#' 由 Copula 参数正算 Kendall's tau，用于参数表交叉校验。
theta_to_tau <- function(family, theta) {
  switch(family,
    clayton = theta / (theta + 2),
    frank = ifelse(theta == 0, 0, 1 - 4 / theta * (1 - .debye1(theta))),
    gumbel = 1 - 1 / theta,
    gaussian = 2 / pi * asin(theta),
    independence = 0,
    stop("Unknown copula family: ", family))
}

#' 由 Kendall's tau 反求 Copula 参数。
#' Clayton、Gumbel、Gaussian 均为闭式；Frank 通过 Debye 函数数值求根。
tau_to_theta <- function(family, tau) {
  if (tau == 0) {
    # 独立情景不代入任何含参数的族公式，避免 0 参数造成的 NaN。
    return(list(theta = NA_real_, method = "independence", tau_check = 0))
  }
  stopifnot(length(tau) == 1L, tau > 0, tau < 1)
  if (family == "clayton") {
    th <- 2 * tau / (1 - tau)
    return(list(theta = th, method = "closed_form",
                tau_check = theta_to_tau(family, th)))
  }
  if (family == "gumbel") {
    th <- 1 / (1 - tau)
    return(list(theta = th, method = "closed_form",
                tau_check = theta_to_tau(family, th)))
  }
  if (family == "gaussian") {
    th <- sin(pi * tau / 2)
    return(list(theta = th, method = "closed_form",
                tau_check = theta_to_tau(family, th)))
  }
  if (family == "frank") {
    f <- function(th) theta_to_tau("frank", th) - tau
    r <- stats::uniroot(f, interval = FRANK_ROOT_INTERVAL,
                        tol = .Machine$double.eps^0.75)
    th <- r$root
    tc <- theta_to_tau("frank", th)
    stopifnot(abs(tc - tau) < FRANK_ROOT_TOL)
    return(list(theta = th, method = "uniroot", tau_check = tc))
  }
  stop("Unknown copula family: ", family)
}

#' 普通 Copula C(u,v) 的直接实现。
#'
#' 该函数与 survival_copula_pkg() 的包实现互相核查（C27）。
#' Gaussian 使用 mvtnorm 计算二元正态矩形概率；这属于独立数值路径，
#' 主结果随后仍与 copula::normalCopula() 的输出比较。
copula_C <- function(family, theta, u, v) {
  n <- max(length(u), length(v))
  u <- rep_len(u, n)
  v <- rep_len(v, n)
  if (family == "independence") return(u * v)
  if (family == "clayton") {
    return((u^(-theta) + v^(-theta) - 1)^(-1 / theta))
  }
  if (family == "gumbel") {
    # 在对数尺度组织公式，减少极大/极小中间数造成的上溢。
    log_c <- -((-log(u))^theta + (-log(v))^theta)^(1 / theta)
    return(exp(log_c))
  }
  if (family == "frank") {
    # 数值稳定的等价变形，避免大 theta 下的相消误差。
    num <- exp(-theta * (u + v)) - exp(-theta * u) -
      exp(-theta * v) + exp(-theta)
    den <- exp(-theta) - 1
    return(-1 / theta * log(num / den))
  }
  if (family == "gaussian") {
    corr <- matrix(c(1, theta, theta, 1), nrow = 2L)
    return(vapply(seq_len(n), function(i) {
      as.numeric(mvtnorm::pmvnorm(
        lower = c(-Inf, -Inf), upper = stats::qnorm(c(u[i], v[i])),
        mean = c(0, 0), corr = corr))
    }, numeric(1)))
  }
  stop("Unknown copula family: ", family)
}

#' 生存 Copula C^S(u,v) = u + v - 1 + C(1-u,1-v)。
#'
#' 这里 u=S_m(k)、v=S_f(k)，输出为两人在第 k 年均生存的概率。
#' 边界必须显式处理：u=1 时返回 v，v=1 时返回 u；
#' 若漏掉生存变换，Clayton 与 Gumbel 的尾部方向会被错误反转。
survival_copula <- function(family, theta, u, v) {
  n <- max(length(u), length(v))
  u <- rep_len(u, n)
  v <- rep_len(v, n)
  out <- numeric(n)
  b_u <- u >= 1
  b_v <- v >= 1
  out[b_u] <- v[b_u]
  out[b_v & !b_u] <- u[b_v & !b_u]
  inner <- !b_u & !b_v
  if (any(inner)) {
    out[inner] <- u[inner] + v[inner] - 1 +
      copula_C(family, theta, 1 - u[inner], 1 - v[inner])
  }
  out
}

#' 用 copula 包重算生存 Copula，仅用于独立一致性核查。
survival_copula_pkg <- function(family, theta, u, v) {
  n <- max(length(u), length(v))
  u <- rep_len(u, n)
  v <- rep_len(v, n)
  out <- numeric(n)
  b_u <- u >= 1
  b_v <- v >= 1
  out[b_u] <- v[b_u]
  out[b_v & !b_u] <- u[b_v & !b_u]
  inner <- !b_u & !b_v
  cp <- switch(family,
    clayton = copula::claytonCopula(theta),
    frank = copula::frankCopula(theta),
    gumbel = copula::gumbelCopula(theta, dim = 2),
    gaussian = copula::normalCopula(theta, dim = 2, dispstr = "un"),
    independence = copula::indepCopula(),
    stop("Unknown copula family: ", family))
  if (any(inner)) {
    cc <- copula::pCopula(cbind(1 - u[inner], 1 - v[inner]), cp)
    out[inner] <- u[inner] + v[inner] - 1 + cc
  }
  out
}

#' 普通 Copula 及其生存 Copula 的下尾/上尾相依系数。
#'
#' Clayton：lambda_L(C)=2^(-1/theta)，上尾为 0。
#' Gumbel ：lambda_U(C)=2-2^(1/theta)，下尾为 0。
#' Frank、Gaussian 与独立 Copula：两尾均为 0。
#' 生存变换交换上下尾，因此 lambda_L(C^S)=lambda_U(C)，反之亦然。
tail_dependence <- function(family, theta) {
  if (family == "independence") {
    lL <- 0
    lU <- 0
  } else if (family == "clayton") {
    lL <- 2^(-1 / theta)
    lU <- 0
  } else if (family == "gumbel") {
    lL <- 0
    lU <- 2 - 2^(1 / theta)
  } else if (family %in% c("frank", "gaussian")) {
    lL <- 0
    lU <- 0
  } else {
    stop("Unknown copula family: ", family)
  }
  list(lambda_L_C = lL, lambda_U_C = lU,
       lambda_L_CS = lU, lambda_U_CS = lL)
}

#' 生成 1 个独立情景 + length(families)*length(taus) 个相依情景的参数表。
build_copula_params <- function(families = COPULA_MAIN, taus = TAU_GRID) {
  rows <- list()
  td <- tail_dependence("independence", NA_real_)
  rows[[1]] <- data.frame(
    copula = "independence", tau = 0, theta = NA_real_, tau_check = 0,
    lambda_L_C = td$lambda_L_C, lambda_U_C = td$lambda_U_C,
    lambda_L_CS = td$lambda_L_CS, lambda_U_CS = td$lambda_U_CS,
    method = "independence")
  for (fam in families) for (tt in taus) {
    p <- tau_to_theta(fam, tt)
    td <- tail_dependence(fam, p$theta)
    rows[[length(rows) + 1]] <- data.frame(
      copula = fam, tau = tt, theta = p$theta, tau_check = p$tau_check,
      lambda_L_C = td$lambda_L_C, lambda_U_C = td$lambda_U_C,
      lambda_L_CS = td$lambda_L_CS, lambda_U_CS = td$lambda_U_CS,
      method = p$method)
  }
  do.call(rbind, rows)
}

#' 生成联合生存概率表；边际唯一来源为 tab_S_marginal.csv。
build_joint_survival <- function(S_marginal, families, taus) {
  stopifnot(all(c("k", "attained_age", "S_female", "S_male") %in%
                  names(S_marginal)))
  u <- S_marginal$S_male
  v <- S_marginal$S_female
  rows <- list()
  rows[[1]] <- data.frame(
    k = S_marginal$k, attained_age = S_marginal$attained_age,
    copula = "independence", tau = 0,
    p_joint = survival_copula("independence", NA_real_, u, v))
  for (fam in families) for (tt in taus) {
    th <- tau_to_theta(fam, tt)$theta
    rows[[length(rows) + 1]] <- data.frame(
      k = S_marginal$k, attained_age = S_marginal$attained_age,
      copula = fam, tau = tt,
      p_joint = survival_copula(fam, th, u, v))
  }
  do.call(rbind, rows)
}
